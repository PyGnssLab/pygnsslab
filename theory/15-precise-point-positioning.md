# 15. Precise point positioning

Can a single receiver, anywhere on the Earth and without a reference station, determine its position to a few millimetres? Yes, if it uses the carrier phase, if the
orbits and clocks of the satellites are known to centimetres, and if nothing that is larger than a centimetre is forgotten. This is *precise point positioning* (PPP). The chapter
builds on the single point position ([chapter 13](13-single-point-positioning.md)), on the filter ([chapter 5](05-kalman-filter.md)), on the observation equations ([chapter 8](08-observation-equations.md)) and on the
models of [chapters 9](09-troposphere.md) to [12](12-tides.md). Here everything comes together.

## 15.1 The idea

A single point position is limited by three things: the broadcast orbits and clocks (about a metre), the atmosphere, and the noise of the code. There are two ways to remove the first.

*Relative positioning* uses a second receiver at a known point. Both see the same errors, and the difference of their observations is almost free of them ([chapter 18](18-baselines.md)).

*Precise point positioning* replaces the reference station by better knowledge. Analysis centres compute the orbits and clocks of all satellites from the data of some hundred stations all over the world and publish them. The orbits
are good to 2 or 3 cm, the clocks to a similar amount when multiplied by $c$ ([Johnston et al., 2017][johnston-2017]). With these products every receiver in the world can position itself on its own ([Zumberge et al., 1997][zumberge-1997]; [Kouba and Héroux, 2001][kouba-heroux-2001]). In a sense the worldwide network is the
reference station, and the products are the means of transport.

What do we have to give in return? Between two neighbouring stations the difference removes many effects without our knowing about them: the antenna offset of the satellite, the tides of the solid Earth, the wind-up of the phase, most of the troposphere. A single
receiver sees them in full size. So PPP needs a complete model of everything above a few millimetres ([Kouba and Héroux, 2001][kouba-heroux-2001]). And it needs time: the ambiguities of the phase are not integers here (or only with further products, [chapter 19](19-ppp-ar.md)), and it takes a while
until the filter knows them. Understanding this *convergence* is the second aim of the chapter.

## 15.2 The observation model

We form the ionosphere-free combinations of code and phase ([chapter 8](08-observation-equations.md)),

```math
P_{IF}=\alpha P_1+\beta P_2,\qquad L_{IF}=\alpha L_1+\beta L_2,\qquad \alpha=\frac{f_1^2}{f_1^2-f_2^2},\quad \beta=-\frac{f_2^2}{f_1^2-f_2^2}. \tag{15.1}
```

Because $\alpha+\beta=1$, everything that is equal on both frequencies stays as it is. Because $\alpha\mu_1+\beta\mu_2=0$, the ionosphere (of first order) disappears. For GPS L1 and L2, $\alpha=2.546$ and $\beta=-1.546$. The observation equations are

```math
\begin{aligned}
P_{IF}^s&=\rho^s+c\,dt_r-c\,dt^s+T^s+\varepsilon_P,\\
L_{IF}^s&=\rho^s+c\,dt_r-c\,dt^s+T^s+\lambda_{NL}\,\omega^s+A^s+\varepsilon_L .
\end{aligned} \tag{15.2}
```

Three remarks on what is hidden in these lines.

**The clock contains code biases.** The receiver delays the code by $b_{IF}=\alpha b_{r,1}+\beta b_{r,2}$. This is common to all satellites and cannot be told from the clock, so we call the sum $c dt_r$.
The code biases of the satellites are not common to all. They are part of the products: a clock product belongs to certain code signals, for GPS to the ionosphere-free combination of the P(Y) codes `C1W` and `C2W` ([Kouba, 2015][kouba-2015]). Whoever observes other codes must
correct them with the published biases.

**The ambiguity is not an integer.** From $A=\alpha (\lambda_1N_1+\beta_1)+\beta (\lambda_2N_2+\beta_2)$ minus the code bias in the clock we see that $A$ is a combination of two integers with real factors, plus the phase biases, minus code biases. ($\beta_1$ and $\beta_2$ with an index are the phase biases of the notation, $\beta$ without an index is the factor of (15.1).) We
estimate it as a real number in metres. It is constant as long as the receiver tracks the satellite without a cycle slip.

**The wind-up has the narrow-lane wavelength.** A turn of the antenna changes both phases by one cycle, that is $\lambda_1$ and $\lambda_2$ in metres. In the combination this becomes

```math
\alpha\lambda_1+\beta\lambda_2=\frac{f_1^2\,(c/f_1)-f_2^2\,(c/f_2)}{f_1^2-f_2^2}=\frac{c\,(f_1-f_2)}{(f_1-f_2)(f_1+f_2)}=\frac{c}{f_1+f_2}=\lambda_{NL}=10.7\ \text{cm}. \tag{15.3}
```

The noise is $\sqrt{\alpha^2+\beta^2}=2.98$ times that of one frequency. The software assumes 0.3 m for a code and 3 mm for a phase observation, times $\sqrt{1+1/\sin^2E}$ for the elevation. At the zenith this gives
$0.3\cdot2.98\cdot\sqrt2=1.3$ m for the ionosphere-free code and 1.3 cm for the phase; at 10° it is 5.2 m and 5.2 cm. The ratio of code and phase, 100 to 1, governs all that follows.

## 15.3 The corrections, in the order in which they are applied

This is the complete list. The order is that of the software. Most steps need results of the ones before.

| | step | size | chapter |
|---|---|---|---|
| 1 | repair jumps of the receiver clock, find cycle slips, reject short arcs | | [14](14-data-quality.md) |
| 2 | subtract the biases of the satellite from code (and phase) | code: up to some metres | [8](08-observation-equations.md) |
| 3 | ionosphere-free combinations | removes metres to tens of metres | [8](08-observation-equations.md), [10](10-ionosphere.md) |
| 4 | time of emission from the code, (13.9) | 0.07 s | [13](13-single-point-positioning.md) |
| 5 | position of the satellite, interpolated between the 5 or 15 minute values | | [7](07-orbits.md) |
| 6 | clock of the satellite, interpolated between the 30 s values | up to 300 km | [7](07-orbits.md) |
| 7 | periodic relativistic clock term $-2 \mathbf r\cdot\mathbf v/c^2$ | up to about 15 m | [7](07-orbits.md) |
| 8 | displacement of the station: solid tide, pole tide, ocean loading | 30 cm, 2 cm, some cm | [12](12-tides.md) |
| 9 | from the marker to the antenna reference point (height and offsets in the file header) | decimetres to metres | [11](11-antennas.md) |
| 10 | rotation of the Earth during the travel time | up to 40 m | [8](08-observation-equations.md) |
| 11 | second-order ionosphere (on request) | up to 1 to 2 cm | [10](10-ionosphere.md) |
| 12 | delay in the gravity field of the Earth (Shapiro) | 1 to 2 cm | [8](08-observation-equations.md) |
| 13 | antenna of the satellite: attitude, offset, variations | up to 3 m, of which some cm change with time | [11](11-antennas.md) |
| 14 | antenna of the receiver: offset, variations | 5 to 15 cm | [11](11-antennas.md) |
| 15 | code variations of the BeiDou-2 satellites | about 1 m on one frequency, 3 m in the ionosphere-free code | section 15.10 |
| 16 | weights from the elevation | | [13](13-single-point-positioning.md) |
| 17 | wind-up of the phase | up to 10 cm, phase only | [11](11-antennas.md) |
| 18 | hydrostatic delay and a priori gradients of the troposphere | 2.3 m at the zenith, 11 to 18 m near the mask | [9](09-troposphere.md) |

What remains after these steps is estimated: position, receiver clock, wet delay, gradients, ambiguities.

An error of a single step is seldom visible as an error message. The solution just converges to a slightly wrong place. So it is worth looking at the numbers once. We take three hours of real data of the station ZIMM, the
products of CODE ([Dach et al., 2026][dach-2026]), and compute the corrections of all satellites for one epoch.

```python
import numpy as np
from pygnsslab import gtime, io, pipeline
from pygnsslab.coords import azimuth_elevation, ecef_to_geodetic
from pygnsslab.models import satellite as satmod, tides
from pygnsslab.models.troposphere import model_delay
from pygnsslab.models.vmf3 import VMF3Grid
from pygnsslab.orbits.sunmoon import sun_moon_ecef
from pygnsslab.positioning.observables import select_signals

C, d = 299792458.0, "tests/data/"
cod = d + "COD0OPSFIN_20241000000_"
prod = pipeline.load_products(cod + "ORB_sample.SP3.gz", cod + "CLK_sample.CLK.gz", d + "igs20_sample.atx.gz", cod + "OSB_GPS_sample.BIA.gz",
                              cod + "01D_01D_ERP.ERP.gz", cod + "ATT_sample.OBX.gz", d + "igs20_2309_satellites_sample.atx.gz")
vmf3 = VMF3Grid.read([d + "V3GR_20240409.H00_sample.gz", d + "V3GR_20240409.H06_sample.gz"], d + "orography_ell_1x1_sample.txt.gz")
obs = io.read_rinex_obs(d + "ZIMM00CHE_R_20241000000_03H_30S_MO.crx.gz")
known = np.array([4331296.7974, 567556.2244, 4633134.1571])                  # coordinates of the CODE network solution of the day

sig = select_signals(obs, "G", require_phase=True)
f1, f2 = sig.freq[0]
comb = np.array([f1**2, -f2**2]) / (f1**2 - f2**2)                            # alpha, beta
k = 120                                                                       # 01:00
t, ok = obs.epochs[k], np.isfinite(sig.code[k]).all(axis=1)
names = [str(s) for s in sig.sats[ok]]
bias = np.array([[prod.bias.find_code_osb(s, c, t)[0] for c in codes] for s, codes in zip(names, sig.code_names[ok])]) @ comb
P = sig.code[k, ok] @ comb - bias                                             # steps 2 and 3
dt0 = prod.ephemeris.state(names, t, -P / C)[1]                               # step 4
xs, dts, vs = prod.ephemeris.state(names, t, -P / C - dt0, velocity=True)     # steps 5 to 7
relativity = -2 * np.sum(xs * (vs + np.cross([0, 0, 7.2921151467e-5], xs)), axis=1) / C
xp, yp, ut1, _ = prod.erp.at(t)
sun, moon = sun_moon_ecef(t, ut1)
tide = tides.solid_earth_tide(known, sun, moon, float(gtime.gmst(t, ut1)), t=t) + tides.pole_tide(known, t, xp, yp)      # step 8
xr = known + tide                                                             # the antenna of ZIMM stands on the marker: step 9 is zero
xe = satmod.sagnac_rotate(xs, np.linalg.norm(xs - xr, axis=1) / C)            # step 10
rho = np.linalg.norm(xe - xr, axis=1)
u = (xe - xr) / rho[:, None]
az, el = azimuth_elevation(xr, xe)
shapiro = satmod.shapiro_delay(xr, xe)                                        # step 12
body = np.stack(prod.attitude.axes(names, t), axis=2)                         # axes of the satellites as columns
nadir, bands = satmod.nadir_angle(xr, xe), ("G01", "G02")
sat_ant, rcv_ant = np.zeros(len(names)), np.zeros(len(names))
receiver = prod.antex.receiver(obs.header.antenna_type)
sky = np.column_stack([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])     # north, east, up
for q, band in zip(comb, bands):
    for i, s in enumerate(names):                                             # step 13
        antenna = prod.antex.satellite(s, t)
        sat_ant[i] += q * (u[i] @ body[i] @ antenna.pco(band) + antenna.pcv(band, nadir[i]))
    rcv_ant += q * (receiver.pcv(band, np.pi / 2 - el, az) - sky @ receiver.pco(band))     # step 14
windup = satmod.phase_windup(xr, xe, body[:, :, 0], body[:, :, 1]) * C / (f1 + f2)         # step 17
lat, lon, h = (float(v) for v in ecef_to_geodetic(xr))
trop = model_delay(vmf3, t, lat, lon, h, el, az)                              # step 18
print("sat  elev  sat clock  relativ. code bias  Earth rot. Shapiro sat ant  rcv ant    tide  wind-up  hydrost.   wet")
for i, s in enumerate(names):
    print(f"{s}{np.degrees(el[i]):6.0f}{-C * dts[i]:11.0f}{-relativity[i]:10.2f}{bias[i]:10.2f}{rho[i] - np.linalg.norm(xs - xr, axis=1)[i]:12.2f}"
          f"{shapiro[i]:8.3f}{sat_ant[i]:8.3f}{rcv_ant[i]:9.3f}{-(u @ tide)[i]:8.3f}{windup[i]:9.3f}{trop.mh[i] * trop.zhd:10.2f}{trop.mw[i] * trop.zwd:7.2f}")
```

```text
sat  elev  sat clock  relativ. code bias  Earth rot. Shapiro sat ant  rcv ant    tide  wind-up  hydrost.   wet
G05    50      50501      2.11     -0.76       12.56   0.014  -0.743   -0.050   0.023   -0.003      2.71   0.14
G07    55      30895     -5.79     -0.12      -11.32   0.014  -0.760   -0.052   0.051   -0.009      2.53   0.13
G09    22     -46062      1.10      0.22      -23.05   0.016  -1.366   -0.028   0.031   -0.012      5.46   0.28
G11    19     189198     -0.45     -0.43       15.53   0.016  -1.912   -0.016  -0.055    0.016      6.34   0.32
G13    36    -192215     -0.49     -0.32       18.80   0.015  -1.263   -0.040   0.001    0.001      3.53   0.18
G14    26    -111387      0.65     -0.36      -10.75   0.016  -1.889   -0.030  -0.028   -0.021      4.71   0.24
G20    66    -114187     -2.44      1.65        7.31   0.013  -1.252   -0.052  -0.002   -0.005      2.26   0.11
G22    10       -997      6.69      0.71       -6.28   0.017  -0.910   -0.001  -0.050   -0.029     11.28   0.58
G30    83     122312     -1.64      0.49       -1.41   0.013  -1.463   -0.049   0.018   -0.009      2.08   0.11
```

All numbers are metres that are added to the distance (the code bias is subtracted from the observation). Two columns are parts of others: the relativistic term is already contained in the satellite clock, and the rotation of the Earth in the distance. The elevation is in degrees. Read the table slowly:

* The satellite clocks reach 190 km. A satellite whose clock is missing in the product is useless.
* The relativistic term is the effect of the slightly elliptical orbit. It is not part of the published clocks ([Kouba, 2015][kouba-2015]).
* The antenna of the satellite is 0.7 to 1.9 m closer to us than its centre of mass, which the orbit describes. Most of this is the same for every direction and would vanish in the clock.
  What counts is the part that differs from satellite to satellite and changes along the orbit.
* The tide moves the station by 7 cm on this night, which appears with different signs in different directions.
* The hydrostatic delay grows from 2.1 m near the zenith to 11 m at 10° elevation. An error of one thousandth in the mapping function is 1 cm there.

If the list is complete, the observations and the model must agree, except for the receiver clock:

```python
model = rho - C * dts + shapiro + sat_ant + rcv_ant + trop.total
r = P - model
print("receiver clock", round(np.median(r), 2), "m;  code minus model minus clock [m]:", np.round(r - np.median(r), 2))
```

```text
receiver clock -7.4 m;  code minus model minus clock [m]: [ 0.11 -1.11  0.    0.16 -1.37  0.24 -0.48  0.74 -0.45]
```

The differences are the noise and the multipath of the ionosphere-free code. All that was hundreds of kilometres before is explained to about a metre, and with the phase we go on to millimetres.

How much does each correction matter for the final position? The engine of the software has a switch for each. We run it for three hours of static data at one epoch per minute, each time without one of the corrections:

```python
from pygnsslab.positioning.ppp import PPPConfig, ppp

minute = obs.select(interval=60)
def run(data=minute, **options):
    return ppp(data, prod.ephemeris, prod.antex, prod.bias, prod.erp, config=PPPConfig(**options), troposphere=vmf3, attitude=prod.attitude)

full = run()
print("complete model minus known coordinates, E N U [mm]:", np.round(1e3 * full.enu(known)[-1]))
for name, option in (("solid Earth tide", "solid_tides"), ("pole tide", "pole_tide"), ("phase wind-up", "windup"),
                     ("satellite antenna", "satellite_antenna"), ("receiver antenna", "receiver_antenna")):
    s = run(**{option: False})
    print(f"without {name:18s} position changes by E N U {np.round(1e3 * (s.enu(known)[-1] - full.enu(known)[-1]))} mm")
```

```text
complete model minus known coordinates, E N U [mm]: [-6.  0. 10.]
without solid Earth tide   position changes by E N U [-19. -65. -41.] mm
without pole tide          position changes by E N U [-0. -0.  3.] mm
without phase wind-up      position changes by E N U [ 17. -10.  -7.] mm
without satellite antenna  position changes by E N U [-59. -22.  90.] mm
without receiver antenna   position changes by E N U [-7.  5. 13.] mm
```

After three hours the complete model is a centimetre from the coordinates that CODE derived from a whole day of data of a worldwide network. Without the satellite antenna the height is 9 cm off, without the
tide the north component 6 cm. Each of the corrections is needed.

## 15.4 The unknowns and how they may change

The filter of [chapter 5](05-kalman-filter.md) needs for each unknown an initial value with its uncertainty and a rule for how it may change from one epoch to the next, the *process noise*. A *random walk* with the density $q$
(unit m/√s) means that the variance grows by $q^2\Delta t$ in the time $\Delta t$.

| unknown | rule | initial σ | what the numbers mean |
|---|---|---|---|
| position, static | constant | 100 m | the start value from the code is not trusted |
| position, kinematic | new at every epoch (or random walk) | 100 m | nothing is assumed about the motion |
| receiver clock | new at every epoch | 100 m | a quartz clock is not predictable at the level of millimetres |
| inter-system bias | random walk, $10^{-3}$ m/√s | 100 m | 6 cm in an hour, 29 cm in a day |
| zenith wet delay | random walk, $10^{-4}$ m/√s | 0.3 m | 6 mm in an hour, 29 mm in a day |
| gradients (static only) | random walk, $10^{-5}$ m/√s | 1 cm | 0.6 mm in an hour, 3 mm in a day |
| ambiguity | constant, new after a cycle slip | 60 m | nothing is known at the start |

Some comments:

**The clock.** "New at every epoch" is done by setting the row and column of the clock in $\mathbf Q$ to zero and its variance to $100^2$ m². Mathematically this is the same as eliminating the clock at every epoch by differences between the satellites. The filter
does it without forming differences, and all correlations remain correct.

**The wet delay.** Weather changes slowly. In a passing front the wet delay moves by some centimetres per hour, on a calm day by millimetres. The value $10^{-4}$ m/√s, or 6 mm/√h, is a compromise ([Kouba, 2015][kouba-2015], names 2 to 5 mm/√h): larger values let noise into the height, smaller ones suppress real
changes. The wet delay takes up everything that behaves like $1/\sin E$, also errors of the hydrostatic delay.

**The kinematic position.** Before the update the position is computed from the code of the same epoch alone. This is only the point around which we linearise. With $\sigma=100$ m it has no influence on the result. The previous epochs enter the new position
only through the ambiguities, the wet delay and the inter-system biases.

All this is true as long as the code really gives the position to 100 m. Four satellites can stand so that it does not. Their lines of sight then lie nearly on a cone, the matrix becomes
singular, and the PDOP grows to hundreds or thousands for some minutes. We found such a case with BeiDou alone at the station BREW: PDOP 7038, position of the epoch wrong by 5 km. The filter believed in the 100 m and stated a standard deviation of
70 m. The equations, linearised far away, also falsified the troposphere and the ambiguities for the next quarter of an hour. So the software computes the standard deviation of the code position first,
$\sigma_0\sqrt{G_{EE}+G_{NN}+G_{UU}}$, and leaves the epoch out if it exceeds the 100 m. With a code noise of 1 m this is a PDOP of 100. The ambiguities survive the gap, and the next good epoch is as accurate as before.

**The ambiguities.** The first value is what makes the first phase observation fit: $A_0=L_{IF}-(\text{model with the present values})$. Its uncertainty is set to 60 m, so the first phase observation of a new arc has no influence on the position. It only sets the ambiguity. From the second epoch
on, the phase carries information.

A cycle slip, a gap or a new satellite means a new ambiguity. If all satellites lose lock at the same time, for instance under a bridge, all ambiguities start again, and with them the convergence.

## 15.5 The design matrix, row by row

Let us write down one epoch with four GPS and two Galileo satellites. The state vector is

```math
\mathbf x=\bigl(\delta\mathbf r,\ c\,dt_r,\ \text{ISB}_E,\ Z_w,\ A^1,\dots,A^6\bigr)^\top . \tag{15.4}
```

The clock $c dt_r$ belongs to GPS, and Galileo has the bias $\text{ISB}_E$ in addition. The derivatives of the equations (15.2) are

```math
\frac{\partial P^s}{\partial\,\delta\mathbf r}=-\mathbf u^s,\quad \frac{\partial P^s}{\partial(c\,dt_r)}=1,\quad
\frac{\partial P^s}{\partial\,\text{ISB}_E}=\begin{cases}1&\text{Galileo}\\0&\text{GPS}\end{cases},\quad
\frac{\partial P^s}{\partial Z_w}=m_w(E^s), \tag{15.5}
```

and the same for the phase, which has in addition $\partial L^s/\partial A^s=1$. With the gradients of the troposphere there are two more columns, $m_g(E)\cos\alpha$ and $m_g(E)\sin\alpha$ ([chapter 9](09-troposphere.md)).

```python
E = np.radians([75.0, 40.0, 25.0, 12.0, 55.0, 18.0])                          # elevations: four GPS, two Galileo
a = np.radians([20.0, 110.0, 230.0, 310.0, 170.0, 60.0])                      # azimuths
gal = np.array([0, 0, 0, 0, 1, 1.0])
n = len(E)
direction = np.column_stack([np.cos(E) * np.sin(a), np.cos(E) * np.cos(a), np.sin(E)])
common = np.column_stack([-direction, np.ones(n), gal, 1 / np.sin(E)])
A = np.vstack([np.hstack([common, np.zeros((n, n))]), np.hstack([common, np.eye(n)])])
print("              E     N     U  clock  ISB    Zw |  A1 ... A6")
for i in range(2 * n):
    print(f"{'code ' if i < n else 'phase'} {'G' if gal[i % n] == 0 else 'E'}{i % n + 1}   " + "".join(f"{v:6.2f}" for v in A[i, :6]) + " | " + "".join(f"{int(v):2d}" for v in A[i, 6:]))
print("rows, columns, rank:", *A.shape, np.linalg.matrix_rank(A), "   rank of the code rows alone:", np.linalg.matrix_rank(A[:n, :6]))
```

```text
              E     N     U  clock  ISB    Zw |  A1 ... A6
code  G1    -0.09 -0.24 -0.97  1.00  0.00  1.04 |  0 0 0 0 0 0
code  G2    -0.72  0.26 -0.64  1.00  0.00  1.56 |  0 0 0 0 0 0
code  G3     0.69  0.58 -0.42  1.00  0.00  2.37 |  0 0 0 0 0 0
code  G4     0.75 -0.63 -0.21  1.00  0.00  4.81 |  0 0 0 0 0 0
code  E5    -0.10  0.56 -0.82  1.00  1.00  1.22 |  0 0 0 0 0 0
code  E6    -0.82 -0.48 -0.31  1.00  1.00  3.24 |  0 0 0 0 0 0
phase G1    -0.09 -0.24 -0.97  1.00  0.00  1.04 |  1 0 0 0 0 0
phase G2    -0.72  0.26 -0.64  1.00  0.00  1.56 |  0 1 0 0 0 0
phase G3     0.69  0.58 -0.42  1.00  0.00  2.37 |  0 0 1 0 0 0
phase G4     0.75 -0.63 -0.21  1.00  0.00  4.81 |  0 0 0 1 0 0
phase E5    -0.10  0.56 -0.82  1.00  1.00  1.22 |  0 0 0 0 1 0
phase E6    -0.82 -0.48 -0.31  1.00  1.00  3.24 |  0 0 0 0 0 1
rows, columns, rank: 12 12 12    rank of the code rows alone: 6
```

With one epoch we have 12 observations and 12 unknowns. Six of the unknowns, the ambiguities, occur in one phase row each. So the six phase observations only determine the six ambiguities, and the other six unknowns must come from
the six codes. **At the first epoch, PPP is nothing but a single point position with the ionosphere-free code.** The phase begins to help when the satellites have moved.

The update itself is that of the extended Kalman filter: predicted observations from the full nonlinear model, differences $\mathbf z$, gain $\mathbf K=\mathbf Q\mathbf A^\top(\mathbf A\mathbf Q\mathbf A^\top+\mathbf R)^{-1}$, new state and covariance. Nothing in it is special
for PPP. All that is special is in the model.

## 15.6 Why the solution converges slowly

### What the phase knows

The phase measures the change of the distance to millimetres but not the distance itself. Take a static receiver, and suppose for a moment that the clock and the troposphere are known. Let the true position be the assumed one plus $\boldsymbol\delta$. Then the observed minus the computed phase of a satellite, after subtraction of an estimated ambiguity $A$, is at
the time $t$

```math
v(t)=-\mathbf u(t)\cdot\boldsymbol\delta-A . \tag{15.6}
```

At the first epoch the ambiguity takes the value $A=-\mathbf u(0)\cdot\boldsymbol\delta$ and the residual is zero: the error of the position hides in the ambiguity. Later the residual is

```math
v(t)=-\bigl[\mathbf u(t)-\mathbf u(0)\bigr]\cdot\boldsymbol\delta . \tag{15.7}
```

**Only the change of the direction to the satellite reveals the error of the position.** A satellite moves by about half a degree per minute across the sky. After ten minutes the direction has changed by 5°, or 0.09 rad. An error of the position of 10 cm then shows up as 9 mm in the residual,
which is just the noise of the ionosphere-free phase. After one hour the change is 30° or 0.5 rad, and 2 cm show up as 1 cm.

This gives a law for the convergence. The information, which is the inverse of the variance, is a sum over all epochs of squared direction changes divided by the variance of the noise. The change grows like $t$, its square like $t^2$, and the sum over the epochs like $t^3$:

```math
\frac1{\sigma^2_{\text{pos}}}\propto\sum_{t_i\le t}\frac{\lVert\mathbf u(t_i)-\mathbf u(0)\rVert^2}{\sigma_L^2}\propto t^3
\quad\Rightarrow\quad \sigma_{\text{pos}}\propto t^{-3/2}. \tag{15.8}
```

Averaging the code alone would only give $t^{-1/2}$. In both cases a higher observation rate helps less than one hopes. It adds epochs but no change of geometry, and the errors of neighbouring epochs are not independent.

### A numerical experiment

The covariance matrix of the filter does not depend on the observed values. So we can study the convergence without data, with only the satellites, the design matrix and the noise. The function follows the table of section 15.4, for a static station with one constellation.

```python
def satellites(t, planes=6, per_plane=4, a=26.56e6, inc=np.radians(55.0)):
    """Earth-fixed positions (n, 3) [m] of satellites in circular orbits at time t [s]."""
    i, j = np.divmod(np.arange(planes * per_plane), per_plane)
    node = 2 * np.pi * i / planes - 7.2921151467e-5 * t
    v = 2 * np.pi * (j / per_plane + i / (planes * per_plane)) + np.sqrt(3.986004418e14 / a**3) * t
    return a * np.column_stack([np.cos(node) * np.cos(v) - np.sin(node) * np.sin(v) * np.cos(inc),
                                np.sin(node) * np.cos(v) + np.cos(node) * np.sin(v) * np.cos(inc), np.sin(v) * np.sin(inc)])

def station(lat, lon, radius=6371e3):
    sl, cl, so, co = np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    return radius * np.array([cl * co, cl * so, sl]), np.array([[-so, co, 0], [-sl * co, -sl * so, cl], [cl * co, cl * so, sl]])

def directions(t, place):
    d = (satellites(t) - place[0]) @ place[1].T
    return d / np.linalg.norm(d, axis=1)[:, None]

def converge(start, epochs, place, step=30.0, phase=True, frozen=False, known_ambiguities=False):
    """Standard deviations of E, N, U [m] after every epoch, and the last covariance matrix."""
    Q = np.diag([100.0**2] * 4 + [0.3**2] + [1e-12 if known_ambiguities else 60.0**2] * 24)
    out = []
    for k in range(epochs):
        u = directions(start + (0 if frozen else k * step), place)
        s = np.where(u[:, 2] > np.sin(np.radians(7.0)))[0]
        m, se = len(s), u[s, 2]
        Q[4, 4] += 1e-4**2 * step                                             # wet delay: random walk
        Q[3, :] = Q[:, 3] = 0.0                                               # clock: new at every epoch
        Q[3, 3] = 100.0**2
        A = np.zeros((2 * m, 29))
        A[:, :5] = np.tile(np.column_stack([-u[s], np.ones(m), 1 / se]), (2, 1))
        A[m + np.arange(m), 5 + s] = 1.0
        scale = 2.98 * np.sqrt(1 + 1 / se**2)
        R = np.concatenate([(0.3 * scale)**2, (0.003 * scale if phase else 1e6 * scale)**2])
        K = np.linalg.solve(A @ Q @ A.T + np.diag(R), A @ Q).T
        Q = Q - K @ A @ Q
        Q = 0.5 * (Q + Q.T)
        out.append(np.sqrt(np.diag(Q)[:3]))
    return np.array(out), Q

place = station(np.radians(47.0), np.radians(8.0))
starts = np.arange(0, 86164, 7200)
def mean_sigma(epochs, **options):
    return np.sqrt(np.mean([converge(s, epochs, place, **options)[0]**2 for s in starts], axis=0))

print("standard deviation E / N / U [cm], mean of 12 start times")
print("minutes       code and phase           code alone      satellites standing still    ambiguities known")
cases = [mean_sigma(241), mean_sigma(241, phase=False), mean_sigma(241, frozen=True), mean_sigma(241, known_ambiguities=True)]
for minutes in (0, 10, 20, 30, 60, 120):
    print(f"{minutes:5d}   " + "   ".join("{:7.1f}{:7.1f}{:7.1f}".format(*(100 * c[2 * minutes])) for c in cases))
```

```text
standard deviation E / N / U [cm], mean of 12 start times
minutes       code and phase           code alone      satellites standing still    ambiguities known
    0     128.7  177.5  309.3     128.8  177.7  309.5     128.7  177.5  309.3       1.5    2.5   15.1
   10      16.0   10.8   33.2      28.3   39.4   96.5      28.3   39.8   98.3       0.3    0.5    3.5
   20       7.1    4.3   13.6      20.3   28.3   81.2      20.4   29.0   82.7       0.2    0.3    1.8
   30       4.4    2.4    6.8      16.8   23.2   73.4      16.8   24.1   74.7       0.2    0.3    1.3
   60       1.8    0.8    1.9      12.2   16.8   57.4      12.0   17.6   62.4       0.1    0.2    0.7
  120       0.7    0.3    0.7       8.4   11.7   41.2       8.6   12.8   51.6       0.1    0.1    0.5
```

![Standard deviations of east, north and up against time for a static station: with code and phase, with code alone, and with known ambiguities](figures/ch15-convergence.svg)

*Simulated covariance of a static PPP with one constellation (24 satellites) at 47° north, averaged over start times during the day. Both axes are logarithmic. The dotted line falls with $t^{-3/2}$.*

Four lessons:

1. **At the start code and phase are as bad as the code alone**, more than a metre.
2. **If the satellites did not move, the phase would be useless.** The third case is the same as the code alone. This is a thought experiment for the GPS satellites but a real one for geostationary satellites, which stand still in the sky.
3. **With motion the convergence is steep**, close to $t^{-3/2}$ as (15.8) says: 10 to 30 cm after ten minutes, 1 to 2 cm after an hour.
4. **With known ambiguities the horizontal position is good to centimetres at once**, and the height follows within minutes. This is why everyone wants to resolve them to integers ([chapters 17](17-integer-ambiguities.md) and [19](19-ppp-ar.md)).

These are formal values. In reality the noise of the code is not independent from epoch to epoch. Reflections change over minutes, so 20 observations in ten minutes count perhaps as two or three. Orbit and clock errors are not noise at all. Real errors are larger than the
formal ones, often by a factor of two or more, and the falling curve becomes flatter after some hours.

## 15.7 Why east is the worst component

In the table above the east component is twice as uncertain as north, once the phase dominates. In the first minutes this is different: the code, which has no preference for a direction of motion, determines *east* better than north, because of the hole in the northern sky. The reason must lie in the motion of the satellites.

Equation (15.7) tells where to look: at the components of $\mathbf u(t)-\mathbf u(0)$. The orbits are inclined by 55°, and the Earth turns to the east below them. The satellites circle the Earth twice in a sidereal day, and seen from the ground the turning of the Earth cancels a good part of their eastward motion. So their tracks run mostly in the
north-south direction. The directions therefore change more in the north component than in the east component.

There is a second effect. The clock is estimated at every epoch, so only the part of the change that *differs* between the satellites counts. In the east component all satellites tend to move the same way, and this common part goes into the clock.

```python
print("latitude   change of u in one hour, RMS: E     N    after removing the common part: E     N    formal sigma after 1 h [mm]: E    N    U")
for lat in (0.0, 47.0, 65.0):
    p = station(np.radians(lat), 0.1)
    raw, reduced = [], []
    for t0 in range(0, 86164, 900):
        u0, u1 = directions(t0, p), directions(t0 + 3600.0, p)
        both = (u0[:, 2] > 0.12) & (u1[:, 2] > 0.12)
        du = (u1 - u0)[both]
        raw.append(du)
        reduced.append(du - du.mean(axis=0))
    raw, reduced = (np.sqrt(np.mean(np.vstack(v)**2, axis=0)) for v in (raw, reduced))
    sigma = 1e3 * np.sqrt(np.mean([converge(s, 121, p)[0][-1]**2 for s in starts], axis=0))
    print(f"{lat:6.0f}{raw[0]:39.2f}{raw[1]:6.2f}{reduced[0]:37.2f}{reduced[1]:6.2f}{sigma[0]:36.0f}{sigma[1]:5.0f}{sigma[2]:5.0f}")
```

```text
latitude   change of u in one hour, RMS: E     N    after removing the common part: E     N    formal sigma after 1 h [mm]: E    N    U
     0                                   0.22  0.37                                 0.15  0.36                                  20    6   23
    47                                   0.22  0.33                                 0.18  0.33                                  18    8   19
    65                                   0.25  0.28                                 0.23  0.28                                  16    9   17
```

![Tracks of the satellites in the sky during one hour, most of them run from north to south](figures/ch15-tracks.svg)

*The sky above 47° north: one hour of motion of the satellites of the simulation at six times of the day. The arrows are the horizontal parts of $\mathbf u(t)$. Blue: the change is larger in north-south direction; orange: larger in east-west direction.*

The ratio of the formal errors follows the ratio of the direction changes. The effect is strongest at the equator, where the tracks are steepest, and weaker at high latitudes.

The effect is real, not only formal ([Ge et al., 2008][ge-2008]). Measured with pygnsslab against the coordinates of CODE, 192 one-hour static sessions with GPS have an RMS error of 27.2 mm in east, 10.0 mm in north and 25.5 mm in height. With ambiguities resolved to integers, the east component is as good as north: 3.6, 4.2 and
14.2 mm. An integer ambiguity cannot absorb an error of the position any more.

## 15.8 Height, clock, troposphere and ambiguity

Several unknowns act on the observations in a similar way, and the filter separates them only by the differences in their *signature*:

* clock: the same for all elevations, $1$;
* height: $-\sin E$;
* wet delay: $1/\sin E$;
* ambiguity: constant for one satellite.

![The signatures of clock, height and wet delay as functions of the elevation; between 30 and 90 degrees they are hardly different from each other](figures/ch15-signatures.svg)

*Effect on the range of a clock error, a height error and an error of the zenith wet delay. The dashed curve shows a sum of clock and height that imitates the wet delay above 30°: only low satellites separate the three.*

Above 30° elevation $1/\sin E$ is almost a combination of a constant and $\sin E$. A receiver that uses only high satellites cannot distinguish a wetter atmosphere from a different height. The low satellites, with all their noise, provide the separation. This is why
PPP uses a low mask (7° in the software, 10° or more for the code-only solution) together with weights that depend on the elevation.

How much does an error of the zenith delay harm the height? We fit $1/\sin E$ by clock and height, for satellites spread evenly over the sky, with the weights of the filter:

```python
print("mask   height error per mm of zenith delay   sigma of the height, wet delay estimated : known   correlation height - wet delay")
for mask in (5, 7, 10, 20, 30):
    s = np.linspace(np.sin(np.radians(mask)), 1.0, 20001)                     # even in sin E = even over the sky
    w = 1 / (1 + 1 / s**2)
    A3 = np.column_stack([-s, np.ones_like(s), 1 / s])
    N = (A3 * w[:, None]).T @ A3
    dh = np.linalg.solve(N[:2, :2], N[:2, 2])[0]
    Q3, Q2 = np.linalg.inv(N), np.linalg.inv(N[:2, :2])
    print(f"{mask:3d}{dh:22.1f}{np.sqrt(Q3[0, 0] / Q2[0, 0]):42.1f}{Q3[0, 2] / np.sqrt(Q3[0, 0] * Q3[2, 2]):40.2f}")
```

```text
mask   height error per mm of zenith delay   sigma of the height, wet delay estimated : known   correlation height - wet delay
  5                   3.5                                       1.9                                   -0.84
  7                   3.3                                       2.0                                   -0.87
 10                   3.1                                       2.3                                   -0.90
 20                   2.3                                       3.6                                   -0.96
 30                   1.8                                       5.6                                   -0.98
```

One millimetre of zenith delay that is not modelled moves the height by about 3 mm. The rule "a centimetre of troposphere is three centimetres of height" is worth remembering. If we estimate the wet delay, the bias disappears, and the price is a height uncertainty that is about twice as large at a mask of 7° and almost six
times at 30°.

The correlations in the filter show the same relations, now together with the ambiguities:

```python
Q = converge(7200, 121, place)[1]
sd = np.sqrt(np.diag(Q))
corr = Q / np.outer(sd, sd)
seen = np.where(directions(7200 + 3600.0, place)[:, 2] > 0.12)[0]
print("after one hour:        E      N      U   clock     Zw")
for name, i in (("height", 2), ("wet delay", 4)):
    print(f"{name:18s}" + "".join(f"{v:7.2f}" for v in corr[i, :5]))
print("clock with the ambiguities:", np.round(corr[3, 5 + seen], 2))
print("sigma of an ambiguity:", np.round(sd[5 + seen], 3), "m;  of the difference of the first two:",
      round(np.sqrt(Q[5 + seen[0], 5 + seen[0]] + Q[5 + seen[1], 5 + seen[1]] - 2 * Q[5 + seen[0], 5 + seen[1]]), 3), "m")
```

```text
after one hour:        E      N      U   clock     Zw
height               0.02  -0.17   1.00   0.28  -0.69
wet delay           -0.27   0.20  -0.69  -0.25   1.00
clock with the ambiguities: [-0.93 -0.89 -0.93 -0.93 -0.93 -0.94 -0.89 -0.94]
sigma of an ambiguity: [0.062 0.065 0.063 0.063 0.065 0.062 0.065 0.064] m;  of the difference of the first two: 0.026 m
```

The clock and the ambiguities are strongly correlated with a negative sign. A constant added to the clock and subtracted from all ambiguities changes no phase observation. Only the code decides about this constant, so it is known only to some centimetres. For the position this does not matter. What the position needs are the
*differences* of ambiguities between satellites, and these are known much better than each ambiguity. The integer methods of [chapter 19](19-ppp-ar.md) use exactly these differences.

## 15.9 A run with real data

Now the three hours of ZIMM. First static, cut into sessions of different length:

```python
def session(first, minutes, **options):
    part = obs.select(start=str(obs.epochs[first]), end=str(obs.epochs[first + 2 * minutes - 1]))
    s = run(part, **options)
    return 1e3 * s.enu(known)[-1]

for minutes in (15, 30, 60, 180):
    e = np.array([session(first, minutes) for first in range(0, 360, 2 * minutes)])
    print(f"{minutes:4d} minutes: {len(e):2d} sessions, RMS E N U [mm]", np.round(np.sqrt(np.mean(e**2, axis=0)), 1))
```

```text
  15 minutes: 12 sessions, RMS E N U [mm] [43.4 20.6 73. ]
  30 minutes:  6 sessions, RMS E N U [mm] [20.7 11.9 31.8]
  60 minutes:  3 sessions, RMS E N U [mm] [16.1  3.  10.4]
 180 minutes:  1 sessions, RMS E N U [mm] [5.6 0.5 9.6]
```

The errors fall roughly as in the simulation and are larger than the formal ones, and east is the worst horizontal component. With a handful of sessions of one night such numbers are uncertain. The numbers of section 15.11 come from hundreds of sessions.

Now we pretend that the receiver moves: a new position at every epoch. The *forward filter* is what a receiver in real time could do. The *smoother* runs backwards afterwards ([Rauch et al., 1965][rauch-1965]; [chapter 5](05-kalman-filter.md)).

```python
for name, smoothing in (("forward filter", False), ("smoothed", True)):
    s = run(obs, mode="kinematic", smoothing=smoothing)
    first, rest = s.statistics(known)["rms"], s.statistics(known, skip=120)["rms"]
    print(f"{name:15s} RMS E N U, all epochs: {np.round(1e3 * first, 0)} mm    without the first hour: {np.round(1e3 * rest, 0)} mm")
```

```text
forward filter  RMS E N U, all epochs: [92. 33. 81.] mm    without the first hour: [24.  8. 10.] mm
smoothed        RMS E N U, all epochs: [ 5.  6. 14.] mm    without the first hour: [ 3.  5. 10.] mm
```

The smoother removes the convergence. An ambiguity is one number for the whole arc. What the filter learns about it during three hours holds for the first minute as well, and the smoother carries it back. In the smoothed solution the first epochs are as good as the others. Whenever a result is not needed at once, smoothing is
the right choice. In a static solution the smoother does not change the position, because the constant position after the last epoch already contains all observations. It only improves the epoch values of the wet delay and the clock.

## 15.10 Details that matter in practice

**Inter-system biases.** Each additional constellation has one bias relative to the clock of the first ([chapter 13](13-single-point-positioning.md)). It contains the difference of the time scales in the products and the different delays in the receiver, and is constant to centimetres over hours. If the first
constellation has no satellite at some epoch, the clock is computed from another one with its known bias.

**GLONASS code.** The satellites of GLONASS transmit on different frequencies ([chapter 20](20-glonass.md)), and the receiver delays each frequency differently, up to several metres ([Kouba, 2015][kouba-2015], section 3). These biases differ between receiver types ([Shi et al., 2013][shi-2013]) and are not in the products. Instead of estimating one bias per satellite the software gives the GLONASS code five times the standard deviation, 25 times less weight.
The phase is not affected: a constant bias per satellite disappears in the float ambiguity.

**BeiDou-2.** The older BeiDou satellites need two exceptions. First, some products give their clocks with another code datum than those of BeiDou-3. In the rapid products of Wuhan University we found a difference of about 15 m. A clock unknown shared by both generations then forces this
difference into the position. The remedy is a separate inter-system bias for BeiDou-2. Second, the satellites themselves falsify their code: between the horizon and the zenith by about a metre on one frequency and three metres in the ionosphere-free combination ([chapter 20](20-glonass.md)). The effect is the same for all receivers and is corrected with a table ([Wanninger and Beer, 2015][wanninger-beer-2015]). Measured with pygnsslab at one station, the correction
reduced the difference of the code residuals between low and high satellites from almost 3 m to 0.4 m. Because of these difficulties BeiDou-2 is not used unless one asks for it.

This is a general lesson. A clock unknown is an assumption: *all these satellites share one offset*. When the assumption is wrong, no residual test helps. The error spreads over everything.

**Outliers in the filter.** After each update the software looks at the residuals of code and phase. An observation is suspicious if its residual is more than four times its standard deviation and also above an absolute limit (3 m for the code, 3 cm for the phase). The worst one is treated, and the update is repeated from the predicted state, up to eight times:

* a bad *code* observation is left out at this epoch;
* a bad *phase* observation is taken for a cycle slip that the detector has missed. Its ambiguity starts again with $\sigma=60$ m.

The second rule is important. If the phase was simply left out, it would be just as wrong at the next epoch. With a new ambiguity the satellite is useful again from the next epoch on.

**The end of an arc.** When a satellite sets, its ambiguity is of no further use for a kinematic solution. In a static solution the information that it gave about position and troposphere is stored in the covariance matrix and is not lost.

## 15.11 Accuracy

The following numbers were measured with pygnsslab: eight stations, 24 hours, CODE products, RMS of the final position of static sessions against the coordinates of the network solution, in millimetres.

| session | systems | sessions | float: E | N | U | integer: E | N | U |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 30 min | GPS | 384 | 58.6 | 21.1 | 44.7 | 4.9 | 5.3 | 17.9 |
| 30 min | GPS+Galileo | 384 | 29.4 | 13.6 | 31.7 | 3.5 | 4.0 | 14.8 |
| 1 h | GPS | 192 | 27.2 | 10.0 | 25.5 | 3.6 | 4.2 | 14.2 |
| 1 h | GPS+Galileo | 192 | 17.3 | 7.1 | 19.3 | 3.1 | 3.4 | 13.0 |
| 2 h | GPS | 96 | 14.0 | 5.3 | 15.0 | 3.1 | 3.3 | 11.8 |
| 2 h | GPS+Galileo | 96 | 8.3 | 4.5 | 13.2 | 2.7 | 2.9 | 11.1 |
| 24 h | GPS | 8 | 4.0 | 1.5 | 5.5 | 0.6 | 1.5 | 6.6 |
| 24 h | GPS+Galileo | 8 | 1.9 | 1.6 | 4.2 | 0.7 | 1.8 | 4.8 |

(The columns refer to the sessions in which integers were found: 88 and 96 % of those of 30 minutes and all of the longer ones.)

![Measured error of static PPP against the length of the session, float and integer](figures/ch15-session-length.svg)

*The table as a figure, GPS only. The float errors fall with the length of the session, in the first hours about like 1/t. The integer solution is good after 30 minutes and gains little afterwards.*

What the table teaches:

* From 30 minutes to 2 hours the float errors halve with every doubling of the time. The formal law (15.8) promises more, because it assumes independent noise.
* After a day a few millimetres remain. They come from the products, the troposphere, the antennas and the loading of the Earth, and no longer from the ambiguities.
* A second constellation helps most in short sessions: more satellites, more changes of geometry at the same time.
* Integers help the horizontal components most, east first. The height of a long session gains nothing. Its errors come from the troposphere and the antennas.

**Kinematic.** With a new position at every epoch, the satellites of one epoch must determine three coordinates, clock and troposphere with the phase alone. Measured with pygnsslab for stations at rest over a whole day, smoothed, GPS and Galileo: 4 to 8 mm in east, 4 to 9 mm in north and 13 to 23 mm in height for six stations with
continuous data, but 45, 23 and 39 mm for one that lost lock on all satellites 17 times. With the forward filter alone and GPS only, the same stations give 65, 43 and 88 mm, dominated by the convergence after the start and after each loss of lock.

**Constellations and signals.** All variants on the same data: twelve stations all over the world on four days of 2026, median error in millimetres, horizontal / up, with integers, Wuhan products
([study](https://github.com/PyGnssLab/pygnsslab/tree/main/studies/accuracy_matrix)):

| | 24 h | 1 h | sessions of 1 h with integers | kinematic, smoothed |
|---|---:|---:|---:|---:|
| GPS L1/L2 | 2.1 / 3.0 | 5.2 / 12.7 | 100 % | 9.2 / 19.4 |
| GPS L1/L5 | 3.2 / 5.5 | 11.9 / 26.8 | 59 % | 19.7 / 41.2 |
| Galileo E1/E5a | 2.7 / 2.2 | 7.0 / 13.7 | 91 % | 11.4 / 22.6 |
| BeiDou-3 B1I/B3I | 4.2 / 5.6 | 10.4 / 17.6 | 85 % | 14.5 / 25.5 |
| GPS+Galileo | 1.8 / 2.5 | 4.6 / 8.0 | 100 % | 8.1 / 15.3 |
| GPS+GLONASS+Galileo+BeiDou-3 | 2.3 / 2.6 | 4.3 / 6.6 | 100 % | 7.2 / 13.3 |

A whole day needs no second constellation. An hour does, and the kinematic solution does. L5 suffers from the number of satellites that send it, not from the signal.

| | static | kinematic |
|---|---|---|
| unknowns | one position for the session | three coordinates per epoch |
| who carries the information from epoch to epoch | position, ambiguities, troposphere | ambiguities, troposphere |
| moderate noise of one epoch | averages out | stays in the position of this epoch |
| typical result | millimetres after a day | 1 cm horizontal, 2 cm height |
| most sensitive to | constant model errors | cycle slips and interruptions |

## 15.12 What the coordinates mean

**The frame.** The coordinates refer to the frame of the orbits, at present IGS20, a realisation of the ITRF2020 ([Altamimi et al., 2023a][altamimi-2023a]; [chapter 3](03-coordinates.md)). The user does not choose it. Changing the products can change the coordinates.

**The epoch.** The position is that of the day of the observation. In Central Europe the ground moves by about 2.5 cm per year in this frame ([Altamimi et al., 2023b][altamimi-2023b]). Two PPP results of the same marker with a year between them differ by this amount, and both are right. To compare with a map or with coordinates in a national system one needs a
transformation with a velocity or a plate motion model ([chapter 24](24-time-series.md)).

**The marker.** The model includes the height and the offsets of the antenna in the file header. If they are wrong, the result is wrong by the same amount, without any sign in the residuals.

**Tides.** The correction removes the complete tidal displacement, including its constant part. The result is a *conventional tide-free* coordinate, as in the ITRF ([Petit and Luzum, 2010][petit-luzum-2010], chapter 7; [chapter 12](12-tides.md)). It must be compared only with coordinates of the same kind.

**The height** is ellipsoidal. For a height above sea level a geoid model is needed.

## 15.13 PPP or a baseline?

| | PPP | baseline ([chapter 18](18-baselines.md)) |
|---|---|---|
| second receiver | none | needed, not too far away |
| coordinates | global frame, at the epoch | relative to the base; its error is passed on |
| models | complete: tides, wind-up, antennas, attitude | most effects cancel over short distances |
| external products | precise orbits, clocks, biases | broadcast orbits are enough for some 10 km |
| time to centimetres | 10 to 60 minutes | seconds to minutes on short baselines |
| typical static accuracy | millimetres after hours | millimetres after minutes to an hour, for short baselines |
| signal gaps | start of a new convergence | new ambiguities within seconds |

PPP cannot give a centimetre at once from nothing. It cannot remove an error of its products, and it cannot find an effect that is missing in its model. A baseline cannot give a position on the ocean, in a region without reference stations or during an earthquake that also moves the base. The two methods complement each other. Network corrections ([chapter 21](21-network-rtk.md))
stand between them.

## 15.14 Products: latency and day boundaries

The best products are not available at once ([Johnston et al., 2017][johnston-2017]; [Kouba, 2015][kouba-2015]):

| product | available after about | use |
|---|---|---|
| ultra-rapid, predicted half | immediately | real time; orbits good to centimetres, predicted clocks only to about a metre |
| rapid | one day | nearly as good as the final ones |
| final | two weeks | the best consistency |

Real-time services transmit corrections to the broadcast orbits and clocks every few seconds. They are not treated in this book.

Three practical rules:

* **Take all products from the same centre and the same line.** Orbits, clocks, biases, attitude and the antenna file belong together ([Kouba, 2015][kouba-2015]; [Loyer et al., 2021][loyer-2021]). The clock of a satellite contains whatever its makers assumed about the antenna. Using another antenna offset than they did shifts the observations of this satellite.
* **Interpolation needs neighbours.** A polynomial through 11 orbit positions is accurate in the middle and poor at the ends. For the first and last hour of a day the orbits of the day before and after are needed.
* **Days do not fit together exactly.** Every daily solution of an analysis centre is computed separately. At midnight the orbits may jump by centimetres ([Griffiths and Ray, 2009][griffiths-ray-2009]) and the clocks of the single satellites by similar amounts. For a filter that runs across midnight such a jump looks like a small cycle slip in every ambiguity. The simplest solution is to process each day on its own.

## 15.15 Common mistakes

* **Trusting the formal errors.** After a day the filter reports less than a millimetre. The real error is several times larger ([chapter 4](04-least-squares.md), section 4.8, with a formula that fits).
* **Forgetting the antenna.** With an unknown antenna type the height can be off by 10 cm. The receiver itself does not know which antenna is connected; somebody has written it into the header.
* **Judging the convergence by the scatter.** A float solution can be very smooth and still be 5 cm away from the truth. The ambiguities change slowly, and so does the error.
* **Mixing product lines**, see above.
* **Too high an elevation mask.** It removes the worst observations and with them the separation of height and troposphere.
* **Estimating everything.** Every additional unknown costs information. In kinematic mode, for example, gradients of the troposphere can hardly be separated from the horizontal position, and the software does not estimate them.

## Summary

* PPP replaces the reference station by precise orbits and clocks and by complete models. The observations are the ionosphere-free code and phase (15.2).
* Unknowns: position, clock (new at every epoch), inter-system biases, zenith wet delay and gradients (random walks), one real-valued ambiguity per satellite arc.
* At the first epoch the phase only determines the ambiguities, and the position comes from the code.
* The phase reveals a position error only through the change of the direction to the satellites (15.7). Formally $\sigma\propto t^{-3/2}$; in practice the errors halve when the time doubles.
* East is the worst horizontal component of float solutions because the satellites move mostly north-south.
* Height, clock and wet delay are separated by low satellites only. 1 mm of unmodelled zenith delay gives about 3 mm of height.
* The smoother gives the first epoch the knowledge of the last.
* Static: some centimetres after one hour, some millimetres after a day. The coordinates are tide-free, in the frame of the orbits, at the epoch of the observations.

## Exercises

**15.1** Compute $\alpha$, $\beta$, the noise factor and $\lambda_{NL}$ for Galileo E1 (1575.42 MHz) and E5a (1176.45 MHz). Why is this pair better than L1 and L2?

**15.2** At the first epoch 9 GPS and 7 Galileo satellites are observed. Count the observations and unknowns of a static PPP without gradients. How many redundant observations are there? What changes at the second epoch if no satellite appears or disappears?

**15.3** The zenith wet delay changes by 3 cm in an hour while a front passes. Compare with the process noise of the filter. What happens if the noise is ten times too small?

**15.4** Show that adding the constant $k$ to the clock and subtracting it from all ambiguities changes neither code residuals (if $k$ is small compared with the code noise) nor phase residuals. Which observations determine $k$, and to what accuracy after 100 epochs with 8 satellites, if the code noise is independent with 1.5 m?

**15.5** The antenna height in the header is 5 cm too small. How does the estimated position change? Is anything visible in the residuals?

**15.6** Derive the law $\sigma\propto t^{-3/2}$ from (15.7) for one satellite and one unknown component, with the ambiguity estimated: the observations are $v_i=-\dot u t_i \delta-A$ for $t_i=0,\Delta t,2\Delta t,\dots$ Write down the $2\times2$ normal matrix, eliminate $A$, and show that $\sigma_\delta^2=12 \sigma_L^2/(\dot u^2t^2n)$ for large $n$.

**15.7** (Computer) Change the function `converge` so that a second constellation, `satellites(t, 3, 8, 29.6e6, np.radians(56))`, with its own inter-system bias is included. By which factor do the standard deviations after 30 minutes improve? Compare with the measured values of the table in 15.11.

**15.8** (Computer) Remove from the static run of section 15.9 the wind-up correction, but process kinematically instead. Is the effect larger or smaller than in static mode? Where does a wind-up error go that is the same for all satellites?

## Where this is used

* `pygnsslab.positioning.ppp`: function `ppp`, options `PPPConfig` (all values of section 15.4 are fields of it), `_rts_smooth` for the smoother.
* `pygnsslab.pipeline`: `ppp_auto` downloads everything and runs it, `ppp_files` works with your files, `load_products` reads them and checks the attitude, `resolve_products` chooses the product line.
* `pygnsslab.orbits.precise.PreciseEphemeris` (steps 4 to 7), `models.tides` (8), `models.satellite` (10, 12, 13, 17), `models.troposphere` and `models.vmf3` (18), `models.beidou` (15).

Simplifications of the software: one receiver, one filter, forward and optionally backward. The residual tests do not consider the redundancy of the single observation. GLONASS code biases are not estimated. The mapping function of the wet delay is applied to everything that is left of the zenith delay.
Ocean loading and the second-order ionosphere are applied on request.

## Further reading

* [Zumberge et al. (1997)][zumberge-1997]: the paper that made precise point positioning known.
* [Kouba and Héroux (2001)][kouba-heroux-2001]: PPP with the orbits and clocks of the IGS, with the list of corrections.
* [Kouba (2015)][kouba-2015]: a practical guide to the IGS products and to the corrections.
* [Teunissen and Montenbruck (2017)][teunissen-montenbruck-2017]: the handbook, with a chapter on PPP.
* [Petit and Luzum (2010)][petit-luzum-2010]: the conventions for tides, frames and relativity.
* [Wanninger and Beer (2015)][wanninger-beer-2015]: the code variations of BeiDou-2.
* [Johnston et al. (2017)][johnston-2017]: the International GNSS Service and its products.

[altamimi-2023a]: appendix-e-bibliography.md#altamimi-2023a
[altamimi-2023b]: appendix-e-bibliography.md#altamimi-2023b
[dach-2026]: appendix-e-bibliography.md#dach-2026
[ge-2008]: appendix-e-bibliography.md#ge-2008
[griffiths-ray-2009]: appendix-e-bibliography.md#griffiths-ray-2009
[johnston-2017]: appendix-e-bibliography.md#johnston-2017
[kouba-2015]: appendix-e-bibliography.md#kouba-2015
[kouba-heroux-2001]: appendix-e-bibliography.md#kouba-heroux-2001
[loyer-2021]: appendix-e-bibliography.md#loyer-2021
[petit-luzum-2010]: appendix-e-bibliography.md#petit-luzum-2010
[rauch-1965]: appendix-e-bibliography.md#rauch-1965
[shi-2013]: appendix-e-bibliography.md#shi-2013
[teunissen-montenbruck-2017]: appendix-e-bibliography.md#teunissen-montenbruck-2017
[wanninger-beer-2015]: appendix-e-bibliography.md#wanninger-beer-2015
[zumberge-1997]: appendix-e-bibliography.md#zumberge-1997
