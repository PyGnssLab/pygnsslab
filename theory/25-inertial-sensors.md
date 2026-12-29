# 25. Satellites and inertial sensors

A car drives under a bridge. For five seconds there is no satellite, and then the receiver has to begin from the start: new ambiguities, positions with errors of metres. Yet the car did nothing surprising. Someone in the back seat with closed eyes could have told roughly where it went, because one *feels* acceleration and rotation. An
*inertial measurement unit* (IMU) feels them too, and measures them a hundred times per second. This chapter explains how its measurements become a trajectory, why this trajectory drifts away, and how satellites and IMU together give more than either of them alone.

We need the Earth-fixed axes and the local axes of [chapter 3](03-coordinates.md), the Kalman filter and the smoother of [chapter 5](05-kalman-filter.md), and baselines with integer ambiguities ([chapters 17](17-integer-ambiguities.md) and [18](18-baselines.md)).

## 25.1 Two methods with opposite weaknesses

| | satellites | inertial sensors |
|---|---|---|
| what is measured | distances | specific force and rotation |
| position | absolute | only the change since the start |
| error | centimetres to metres, does not grow | tiny over a second, grows faster and faster |
| rate | 1 to 10 per second | 100 per second and more |
| disturbed by | buildings, trees, tunnels, interference | nothing from outside |
| attitude | only with several antennas | yes |

Each is good where the other is bad. The IMU carries the position through the gaps and shows which satellite observation cannot be right. The satellites stop the drift and tell the errors of the sensors.

The computation of a trajectory from inertial sensors alone is called *inertial navigation*, and the device that does it an *inertial navigation system* (INS). The standard textbooks are [Groves (2013)][groves-2013] and [Farrell and Barth (1999)][farrell-barth-1999].

## 25.2 What an IMU measures

An IMU contains three *gyroscopes* and three *accelerometers*, one for each of three perpendicular axes. We call these axes the **body axes** and choose them as

* first axis: forward,
* second axis: to the right,
* third axis: down.

**Gyroscopes** measure the angular rate $\boldsymbol\omega$ about each axis. "Rotation relative to what?" is a fair question. Relative to the stars, or, more precisely, to axes that do not rotate. A gyroscope on a table therefore measures the rotation of the Earth, 15° per hour.

**Accelerometers** do not measure the acceleration. Think of a small mass on a spring in a box. The spring shows the force that the box has to apply to keep the mass with it. In free fall the spring shows nothing, although the box accelerates. On a table it shows 9.8 m/s² upwards, although nothing moves. What the spring shows is the **specific force**

```math
\mathbf f=\mathbf a-\mathbf g , \tag{25.1}
```

the acceleration $\mathbf a$ minus the gravity $\mathbf g$. No instrument inside of the box can separate the two. This has two consequences that govern the whole chapter:

* To obtain the acceleration we must add the gravity from a model. For this we need to know which way is down *in the body axes*. An error of the attitude therefore becomes an error of the acceleration.
* At rest the accelerometers show which way is down.

An example. A vehicle stands on a slope. It is rolled to the right by 1.5°, and its nose points down by 2.0°.

```python
import numpy as np

omega, lat, g = 7.292115e-5, np.radians(41.0), 9.80
roll, pitch = np.radians([1.5, -2.0])
f = g * np.array([np.sin(pitch), -np.sin(roll) * np.cos(pitch), -np.cos(roll) * np.cos(pitch)])      # forward, right, down
print("specific force at rest [m/s^2]:", f.round(3), " its size:", np.linalg.norm(f).round(3))
measured = f + [0.03, 0.0, 0.0]                                                    # a small error of the forward sensor
print("roll and pitch computed from it [deg]: %.2f and %.2f" % tuple(np.degrees([np.arctan2(-measured[1], -measured[2]), np.arcsin(measured[0] / g)])))
print("rotation of the Earth [deg/h]: north %.1f, down %.1f" % tuple(np.degrees([omega * np.cos(lat), -omega * np.sin(lat)]) * 3600))
```

```text
specific force at rest [m/s^2]: [-0.342 -0.256 -9.791]  its size: 9.8
roll and pitch computed from it [deg]: 1.50 and -1.82
rotation of the Earth [deg/h]: north 11.4, down -9.9
```

The third component is negative, because the force points up and the third axis down. A sensor error of 0.03 m/s² tilts the result by $0.03/9.8=0.003$ rad, that is 0.18°. Keep this ratio in mind. *A horizontal acceleration of 1 % of gravity and a tilt of 0.57° look the same to an IMU.*

## 25.3 Attitude

The attitude is the rotation between the body axes and the axes in which we compute. We describe it with a matrix $\mathbf C$ that turns components in body axes into components in Earth-fixed axes:

```math
\mathbf v^{\text{Earth}}=\mathbf C\,\mathbf v^{\text{body}} . \tag{25.2}
```

People prefer three angles relative to north, east and down: the **heading** $\psi$ (clockwise from north), the **pitch** $\theta$ (nose up), and the **roll** $\phi$ (right side down). From the local axes the vehicle is turned first by the heading about the vertical, then by the pitch about its right axis, then by the roll about its forward axis:

```math
\mathbf C^{\text{NED}}=
\begin{pmatrix}\cos\psi&-\sin\psi&0\\\sin\psi&\cos\psi&0\\0&0&1\end{pmatrix}
\begin{pmatrix}\cos\theta&0&\sin\theta\\0&1&0\\-\sin\theta&0&\cos\theta\end{pmatrix}
\begin{pmatrix}1&0&0\\0&\cos\phi&-\sin\phi\\0&\sin\phi&\cos\phi\end{pmatrix}. \tag{25.3}
```

The angles are for people. The computation uses the matrix, because the angles fail when the nose points straight up.

**A rotation by a vector.** Let $\boldsymbol\varphi$ be a vector whose direction is the axis of a rotation and whose length $\varphi$ is the angle. The matrix of this rotation is

```math
\mathbf R(\boldsymbol\varphi)=\mathbf I+\frac{\sin\varphi}{\varphi}[\boldsymbol\varphi\times]+\frac{1-\cos\varphi}{\varphi^2}[\boldsymbol\varphi\times]^2,\qquad
[\boldsymbol\varphi\times]=\begin{pmatrix}0&-\varphi_3&\varphi_2\\\varphi_3&0&-\varphi_1\\-\varphi_2&\varphi_1&0\end{pmatrix}. \tag{25.4}
```

The matrix $[\boldsymbol\varphi\times]$ performs the vector product, $[\boldsymbol\varphi\times]\mathbf a=\boldsymbol\varphi\times\mathbf a$. For small angles $\mathbf R(\boldsymbol\varphi)\approx\mathbf I+[\boldsymbol\varphi\times]$. We will use this form often.

**The order matters.** Turn a book by 90° about one axis and then about another, and do it again in the other order: the results differ. So it is not allowed to add the angular rates of a second about each axis and to turn by the sums, unless the axis of rotation stays the same. For two short rotations one after the other, the vector of the
combined rotation is

```math
\boldsymbol\varphi\approx\boldsymbol\varphi_1+\boldsymbol\varphi_2+\tfrac12\,\boldsymbol\varphi_1\times\boldsymbol\varphi_2 . \tag{25.5}
```

The last term is the **coning** correction ([Savage, 1998a][savage-1998a]). It has its name from a motion in which it is large: an axis that moves on the surface of a cone. The gyroscope along this axis shows nothing at all, and still the body turns about it. Vibrating vehicles do this all the time. The example shows an axis that moves
on a cone of 1° five times per second.

```python
def skew(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])


def turn(phi):
    a = np.linalg.norm(phi)
    if a < 1e-12:
        return np.eye(3) + skew(phi)
    return np.eye(3) + np.sin(a) / a * skew(phi) + (1 - np.cos(a)) / a**2 * skew(phi) @ skew(phi)


x, y = np.radians([90.0, 0, 0]), np.radians([0, 90.0, 0])
print("the order matters: the third axis goes to", (turn(x) @ turn(y))[:, 2].round() + 0.0, "or to", (turn(y) @ turn(x))[:, 2].round() + 0.0)

size, rate, dt = np.radians(1.0), 2 * np.pi * 5.0, 0.005                         # 200 measurements per second
t = np.arange(12001) * dt
w = size * rate * np.column_stack([-np.sin(rate * t), np.cos(rate * t), np.zeros_like(t)])     # third gyroscope: always zero
exact, sums, corrected = np.eye(3), np.eye(3), np.eye(3)
for k in range(0, 12000, 20):                                                     # steps of 0.1 s
    small = 0.5 * (w[k:k + 20] + w[k + 1:k + 21]) * dt
    for phi in small:
        exact = exact @ turn(phi)
    before = np.vstack([np.zeros(3), np.cumsum(small, axis=0)[:-1]])               # rotation since the beginning of the step
    sums = sums @ turn(small.sum(axis=0))
    corrected = corrected @ turn(small.sum(axis=0) + 0.5 * np.cross(before, small).sum(axis=0))
print("turned about the third axis after 60 s [deg]: true %.2f, with sums %.2f, with the correction %.2f"
      % tuple(np.degrees(np.arctan2(m[1, 0], m[0, 0])).round(2) + 0.0 for m in (exact, sums, corrected)))
```

```text
the order matters: the third axis goes to [1. 0. 0.] or to [ 0. -1.  0.]
turned about the third axis after 60 s [deg]: true 16.31, with sums 0.00, with the correction 16.31
```

Without the correction the heading would be wrong by 16° after a minute, although every single measurement was perfect.

## 25.4 From the measurements to a trajectory

We compute in Earth-fixed axes, because the satellites are given there. These axes rotate with the angular rate $\boldsymbol\omega_E$ of the Earth. The equations are

```math
\begin{aligned}
\dot{\mathbf C}&=\mathbf C\,[\boldsymbol\omega\times]-[\boldsymbol\omega_E\times]\,\mathbf C\\
\dot{\mathbf v}&=\mathbf C\,\mathbf f+\mathbf g(\mathbf r)-2\,\boldsymbol\omega_E\times\mathbf v\\
\dot{\mathbf r}&=\mathbf v .
\end{aligned} \tag{25.6}
```

Read them from top to bottom:

* The attitude changes with the measured rotation. The rotation of the Earth is part of the measurement and must be taken away.
* The velocity changes with the specific force, turned into Earth-fixed axes, plus gravity. This is (25.1) solved for the acceleration. The last term is the *Coriolis acceleration*, which appears because our axes rotate. For a car with 30 m/s it is 4 mm/s². This is small, but after a minute it amounts to 8 m.
* $\mathbf g$ contains the attraction of the Earth and the centrifugal acceleration. A formula with the attraction of a sphere and the term $J_2$ of [chapter 7](07-orbits.md) agrees with the gravity of the ellipsoid to better than $10^{-6}$ m/s². The real gravity typically deviates from it by some $10^{-4}$ m/s². Only the best sensors notice this.

This way of working is called **strapdown** navigation: the sensors are fixed ("strapped down") to the vehicle, and the computer follows the rotation. Older systems kept the sensors level with motors.

**In steps.** The measurements come at 100 per second or more. The step of the filter can be longer, for instance 0.1 s. Within a step the measurements are summed up:

1. The rotation vector $\boldsymbol\varphi$ from the angular rates, with the coning correction (25.5).
2. The change of velocity $\Delta\mathbf v$ in the body axes *at the beginning of the step*. Each small part $\mathbf f\Delta t$ was measured in axes that have turned since then, so it is turned back: $\Delta\mathbf v=\sum\left(\mathbf f\Delta t+\boldsymbol\varphi_{\text{so far}}\times\mathbf f\Delta t\right)$. The second part is the *sculling* correction ([Savage, 1998b][savage-1998b]).
3. Velocity, position, and attitude are advanced with (25.6).

## 25.5 How the errors grow

Suppose that a vehicle stands still or drives slowly, and that one accelerometer has a constant error $b_a$, a *bias*. Two integrations give the position error

```math
\delta r=\tfrac12\,b_a\,t^2 . \tag{25.7}
```

A gyroscope with the bias $b_g$ tilts the computed axes by $b_gt$. Because of the tilt, a part $g b_gt$ of gravity is taken for a horizontal acceleration. Two more integrations:

```math
\delta r=\tfrac16\,g\,b_g\,t^3 . \tag{25.8}
```

The third power is the reason why gyroscopes decide about the quality of an IMU. Finally the noise. The sum of white noise is a random walk ([chapter 5](05-kalman-filter.md)). The data sheets give its size as the *angle random walk* $N_g$ in degrees per square root of an hour, and the *velocity random walk* $N_a$. The standard deviation of the angle after the time $t$ is $N_g\sqrt t$. By integrating random walks we find (exercise 25.3)

```math
\sigma_r=N_a\sqrt{\frac{t^3}{3}}\qquad\text{and}\qquad\sigma_r=g\,N_g\sqrt{\frac{t^5}{20}} . \tag{25.9}
```

The next program computes the sum of all four for typical sensors. The biases are those that remain after the filter of section 25.7 has estimated them.

```python
deg, mg = np.pi / 180, 9.81e-3
#              gyro bias [deg/h], accelerometer bias [mg], angle random walk [deg/sqrt(h)], velocity random walk [m/s/sqrt(h)]
classes = {"consumer": (60, 1.0, 1.5, 0.3), "industrial": (20, 0.3, 0.6, 0.1), "tactical": (1, 0.1, 0.1, 0.05), "navigation": (0.01, 0.03, 0.005, 0.02)}
print("position error [m] after    5 s     10 s     30 s     60 s    300 s")
for name, (bg, ba, ng, na) in classes.items():
    bg, ba, ng, na = bg * deg / 3600, ba * mg, ng * deg / 60, na / 60
    s = np.array([5.0, 10.0, 30.0, 60.0, 300.0])
    parts = [ba * s**2 / 2, g * bg * s**3 / 6, na * np.sqrt(s**3 / 3), g * ng * np.sqrt(s**5 / 20)]
    print(f"{name:22s}" + "".join(f"{v:9.2f}" for v in np.sqrt(sum(p**2 for p in parts))))
```

```text
position error [m] after    5 s     10 s     30 s     60 s    300 s
consumer                   0.15     0.75    14.37   107.50 12922.02
industrial                 0.05     0.25     4.86    36.22  4319.45
tactical                   0.01     0.06     0.59     3.04   239.88
navigation                 0.00     0.02     0.14     0.54    14.34
```

A sensor for a few euros loses the position by 100 m in a minute, one for the price of a car by some decimetres. For the first seconds, the difference is much smaller. This is why even a cheap IMU helps under a bridge.

**Not for ever.** The formulas hold for some minutes. If the position is wrong by $\delta r$, then the computed direction of gravity is wrong too, by $\delta r/R$ with the radius $R$ of the Earth. The acceleration of the error is $-g \delta r/R$: a force that pulls back, as in a pendulum. The horizontal error oscillates
with the period $2\pi\sqrt{R/g}=84.4$ minutes, the *Schuler period*. In the height the sign is opposite. Higher up the gravity is weaker, so a vehicle that believes itself too high computes too little gravity, believes that it accelerates upwards, and the error grows exponentially. No INS can keep the height for hours without help.

### Reading the noise from a record at rest

How do we find $N_g$ and the stability of the bias? Let the IMU lie still for some hours and compute the Allan deviation of [chapter 2](02-time.md) from the angular rates ([El-Sheimy et al., 2008][el-sheimy-2008]). It compares the means of neighbouring intervals of the length $\tau$:

![Allan deviation of a simulated gyroscope](figures/ch25-allan.svg)

*Figure 25.1. Allan deviation of a simulated gyroscope. The dashed line is the white noise that was put in, $N_g/\sqrt\tau$. It can be read at $\tau=1$ s. The lowest part of the curve shows how well a mean can know the bias.*

* White noise averages out: the curve falls with the slope $-\frac12$. The value at $\tau=1$ s is $N_g$.
* Then the bias itself changes, and longer averaging does not help any more. The minimum is a measure of the *bias instability*.

In a vehicle the engine and the road shake the sensors, and errors of the scale appear with every movement. The noise that a filter should assume is therefore several times larger than the value of the data sheet.

## 25.6 The first attitude

To start (25.6), position, velocity, and attitude must be known. The satellites give the first two. The third is the problem.

**Roll and pitch** follow from the specific force at rest, as in section 25.2. An accelerometer bias of $b_a$ tilts them by $b_a/g$.

**The heading** is hard. The gyroscopes could show the direction of the axis of the Earth: the component of its rotation to the north is about 11° per hour at the latitude of the example. A bias of 20° per hour is larger than that. *Gyrocompassing* works only with sensors of the navigation class. For all others the heading must come from motion: the satellites tell in which direction the
vehicle accelerates in Earth-fixed axes, and the IMU in which direction in body axes.

It would be simple to take the direction of the velocity as the heading. But a car that drives backwards, a boat in a current, or an IMU that is mounted at an angle would then start with a wrong attitude. Better is a method without any assumption. We use axes that do not rotate and coincide with the Earth-fixed axes at the time 0. In these axes, integrate (25.6) once:

```math
\boldsymbol\alpha(t)=\mathbf C_0\,\boldsymbol\beta(t),\qquad
\boldsymbol\alpha(t)=\mathbf v(t)-\mathbf v(0)-\int_0^t\mathbf g\,ds,\qquad
\boldsymbol\beta(t)=\int_0^t\mathbf R(s)\,\mathbf f(s)\,ds . \tag{25.10}
```

* $\boldsymbol\alpha$ is the change of the velocity without the part of the attraction of the Earth. It comes from the satellites and a formula.
* $\boldsymbol\beta$ is the same quantity from the IMU, in the body axes of the time 0. $\mathbf R(s)$, the rotation of the body since then, comes from the gyroscopes.
* $\mathbf C_0$ is the attitude at the beginning, the only unknown.

Every epoch gives one pair of vectors. We look for the rotation that turns all $\boldsymbol\beta_k$ as well as possible into $\boldsymbol\alpha_k$:

```math
\sum_kw_k\left|\boldsymbol\alpha_k-\mathbf C_0\boldsymbol\beta_k\right|^2\to\min . \tag{25.11}
```

[Wahba (1965)][wahba-1965] posed this problem for the attitude of satellites, and [Wu and Pan (2013)][wu-pan-2013] applied it to a moving vehicle. The solution is one singular value decomposition: with $\sum w_k\boldsymbol\alpha_k\boldsymbol\beta_k^\top=\mathbf U\mathbf D\mathbf V^\top$ we have $\mathbf C_0=\mathbf U \mathrm{diag}(1,1,\det\mathbf U\det\mathbf V) \mathbf V^\top$.

If the vehicle stands or drives straight ahead at a constant speed, all vectors $\boldsymbol\alpha_k$ point up, and the rotation about the vertical remains unknown. **Without acceleration there is no heading.** A start at a traffic light is enough for about a degree.

## 25.7 The filter of the errors

Now both are combined. The trajectory of (25.6) is nonlinear, but its *errors* are small, and small errors obey linear equations. The filter therefore does not estimate the trajectory but its errors. This is the **error state filter**. The states are

```math
\mathbf x=\begin{pmatrix}\boldsymbol\psi&\delta\mathbf v&\delta\mathbf r&\delta\mathbf b_g&\delta\mathbf b_a\end{pmatrix}^\top , \tag{25.12}
```

15 numbers: the attitude error as a small rotation, $\mathbf C_{\text{true}}=(\mathbf I+[\boldsymbol\psi\times]) \mathbf C$, the errors of velocity and position, and those of the biases. They develop as

```math
\begin{aligned}
\dot{\boldsymbol\psi}&=-\boldsymbol\omega_E\times\boldsymbol\psi-\mathbf C\,\delta\mathbf b_g+\text{noise}\\
\delta\dot{\mathbf v}&=-(\mathbf C\mathbf f)\times\boldsymbol\psi-\mathbf C\,\delta\mathbf b_a-2\,\boldsymbol\omega_E\times\delta\mathbf v+\mathbf G\,\delta\mathbf r+\text{noise}\\
\delta\dot{\mathbf r}&=\delta\mathbf v .
\end{aligned} \tag{25.13}
```

$\mathbf G$ is the change of gravity with the position, the origin of the Schuler period. The biases are first-order Gauss-Markov processes, equation (5.15). The most important term is the first one of the second line, because it connects the attitude with the velocity:

> A wrong attitude turns the specific force into a wrong direction, and the velocity goes astray. The satellites notice the wrong velocity, and the covariances of the filter lead back from it to the attitude.

So the attitude is found although no satellite measures it. A tilt is always visible, because gravity always acts. A wrong heading only turns *horizontal* accelerations. As long as the vehicle drives straight ahead, its error grows slowly and unnoticed. At the next curve it becomes visible and is corrected.

**The measurement.** The satellites give the position of the antenna, not that of the IMU. If $\boldsymbol\ell$ is the vector from the IMU to the antenna in body axes, the **lever arm**, then

```math
\begin{aligned}
\mathbf r_A&=\mathbf r+\mathbf C\,\boldsymbol\ell\\
\mathbf y-\hat{\mathbf y}&=\mathbf r_{\text{GNSS}}-\mathbf r-\mathbf C\boldsymbol\ell
=\begin{pmatrix}-[(\mathbf C\boldsymbol\ell)\times]&\mathbf 0&\mathbf I&\mathbf 0&\mathbf 0\end{pmatrix}\mathbf x+\boldsymbol\varepsilon .
\end{aligned} \tag{25.14}
```

A wrong lever arm is a systematic error that turns with the vehicle. It should be measured to a centimetre. If it was not, a drive with curves shows it (exercise 25.6). The velocity of the antenna is $\mathbf v+\mathbf C(\boldsymbol\omega\times\boldsymbol\ell)$: in a curve, an antenna 1 m away from the IMU moves with another velocity, at 30° per second by 0.5 m/s.

After every measurement, the estimated errors are taken out of the trajectory and set to zero in the filter. The next step starts from the corrected trajectory, so the errors stay small and the linear equations stay valid.

### The filter in the plane

The following program contains the whole idea in two dimensions: a vehicle on a plane, one gyroscope, two accelerometers, and a GNSS position with 5 cm noise every second. It drives off after 10 seconds, straight ahead at first, and from the 60th second in curves. The heading at the beginning is wrong by 5°, as after a rough alignment.

```python
rng = np.random.default_rng(3)
dt, n = 0.1, 3000                                                                # five minutes
t = np.arange(n + 1) * dt
speed = 12 * np.clip((t - 10) / 10, 0, 1)
heading = np.radians(30) + np.radians(80) * np.sin(2 * np.pi * np.clip(t - 60, 0, None) / 60)
ahead = lambda h: np.array([np.sin(h), np.cos(h)])                               # unit vectors, components east and north
right = lambda h: np.array([np.cos(h), -np.sin(h)])
v = speed * ahead(heading)
r = np.cumsum(np.column_stack([np.zeros(2), 0.5 * (v[:, 1:] + v[:, :-1]) * dt]), axis=1)
a = np.gradient(v, dt, axis=1)
bias = np.array([np.radians(150) / 3600, 0.03, -0.04])                           # gyroscope [rad/s], accelerometers [m/s^2]
noise_g, noise_a = np.radians(0.6) / 60, 0.1 / 60                                 # random walks of the class "industrial"
gyro = np.gradient(heading, dt) + bias[0] + rng.normal(size=n + 1) * noise_g / np.sqrt(dt)
force = np.array([np.sum(a * ahead(heading), 0) + bias[1], np.sum(a * right(heading), 0) + bias[2]]) + rng.normal(size=(2, n + 1)) * noise_a / np.sqrt(dt)
gnss = r + rng.normal(size=r.shape) * 0.05


def navigate(visible, start=35, sigma=5):
    """Errors in x: heading, velocity (2), position (2), biases (3).  Heading at the beginning and its standard deviation [deg]."""
    h, vel, pos, b = np.radians(start), np.zeros(2), gnss[:, 0].copy(), np.zeros(3)
    Q = np.diag([np.radians(sigma), 0.1, 0.1, 0.05, 0.05, np.radians(500) / 3600, 0.05, 0.05]) ** 2
    log = []
    for k in range(n):
        ff, fr = 0.5 * (force[:, k] + force[:, k + 1]) - b[1:]                      # forward and right
        middle = h + 0.5 * dt * (gyro[k] - b[0])
        acc = ahead(middle) * ff + right(middle) * fr
        h, pos, vel = h + dt * (0.5 * (gyro[k] + gyro[k + 1]) - b[0]), pos + dt * vel + 0.5 * dt**2 * acc, vel + dt * acc
        Phi = np.eye(8)                                                          # (25.13)
        Phi[1:3, 0] = dt * (right(middle) * ff - ahead(middle) * fr)
        Phi[3:5, 1:3] = dt * np.eye(2)
        Phi[0, 5], Phi[1:3, 6], Phi[1:3, 7] = -dt, -dt * ahead(middle), -dt * right(middle)
        Q = Phi @ Q @ Phi.T + np.diag([noise_g**2, noise_a**2, noise_a**2, 0, 0, 0, 0, 0]) * dt
        if (k + 1) % 10 == 0 and visible(t[k + 1]):
            A = np.zeros((2, 8))
            A[:, 3:5] = np.eye(2)
            K = Q @ A.T @ np.linalg.inv(A @ Q @ A.T + 0.05**2 * np.eye(2))
            x = K @ (gnss[:, k + 1] - pos)
            h, vel, pos, b = h + x[0], vel + x[1:3], pos + x[3:5], b + x[5:]         # take the errors out of the trajectory
            Q = (np.eye(8) - K @ A) @ Q
        log.append([h - heading[k + 1], np.sqrt(Q[0, 0]), np.linalg.norm(pos - r[:, k + 1]), np.sqrt(Q[3, 3] + Q[4, 4]), *b])
    return np.array(log)


log = navigate(lambda s: True)
for s in (10, 15, 20, 60, 120, 300):
    e = log[10 * s - 1]
    print(f"after {s:3d} s: heading wrong by {np.degrees(e[0]):6.2f} deg (standard deviation {np.degrees(e[1]):5.2f}), position by {e[2]:.3f} m ({e[3]:.3f})")
print("biases found: %.0f deg/h, %.3f and %.3f m/s^2" % (np.degrees(log[-1, 4]) * 3600, log[-1, 5], log[-1, 6]))
log = navigate(lambda s: not 200 < s <= 260)
print("no satellites from 200 to 260 s; position error after 10, 30, 60 s:", ", ".join(f"{log[10 * (200 + s) - 1, 2]:.2f} m ({log[10 * (200 + s) - 1, 3]:.2f})" for s in (10, 30, 60)))
```

```text
after  10 s: heading wrong by   5.63 deg (standard deviation  5.12), position by 0.030 m (0.054)
after  15 s: heading wrong by   0.03 deg (standard deviation  0.61), position by 0.018 m (0.054)
after  20 s: heading wrong by  -0.27 deg (standard deviation  0.47), position by 0.051 m (0.050)
after  60 s: heading wrong by  -1.10 deg (standard deviation  1.36), position by 0.029 m (0.035)
after 120 s: heading wrong by   0.00 deg (standard deviation  0.05), position by 0.040 m (0.038)
after 300 s: heading wrong by  -0.05 deg (standard deviation  0.05), position by 0.064 m (0.038)
biases found: 152 deg/h, 0.030 and -0.040 m/s^2
no satellites from 200 to 260 s; position error after 10, 30, 60 s: 0.12 m (0.12), 0.13 m (0.56), 0.23 m (1.10)
```

![Error of the heading and of the position in the example](figures/ch25-plane.svg)

*Figure 25.2. The example. Above: error of the heading and its standard deviation. Below: error of the position when the satellites are missing between 200 and 260 s.*

Read the output from top to bottom.

* As long as the vehicle stands, the heading does not become better. A vehicle at rest cannot tell its heading.
* Five seconds after the start it is known to about half a degree.
* While the vehicle drives straight ahead, from 20 to 60 s, the uncertainty *grows*: the bias of the gyroscope is not yet known. In the curves it falls to 0.05°.
* The biases are found, 150° per hour among them.
* After one minute without satellites the filter expects an error of 1.1 m. This time it is only 0.2 m; other random numbers give up to 2 m. The table of section 25.5 gave tens of metres for this class. In the plane there is no tilt, and the tilt is the largest part of the error. A real vehicle is worse.

One run proves nothing. Repeated with 30 different series of random numbers, the position error at the end of the gap is on average (RMS) 0.97 times the standard deviation that the filter states. It should be 1, so the filter is honest.

**A bad start spoils more than the start.** Repeat the same with `start=0, sigma=40`, so that the heading is wrong by 30° at the beginning. The curves soon correct it, and nothing looks suspicious. But now the errors in the gap, more than three minutes later, are 3.3 times as large as stated. Two things have happened. The equations (25.13) hold for small errors, and 30° is not small. And the matrix
$\boldsymbol\Phi$ is computed with estimated biases. When these change, the filter combines equations that do not fit together, and takes from them information that does not exist: the standard deviation of the heading falls from 40° to less than 30° while the vehicle stands. Later measurements cannot take this false certainty away. Therefore the first attitude should come from a method that needs no start value
(section 25.6), and the filter should begin only then.

## 25.8 Loose or tight?

The filter above uses *positions*. This is the **loose coupling**: a GNSS program computes positions, and a second filter combines them with the IMU. It is simple and works with every receiver. But it has weaknesses:

* With three satellites there is no position, so the three observations are lost.
* The GNSS program knows nothing about the IMU. After every bridge it searches the ambiguities anew.
* A position that is wrong because of reflected signals looks like any other.

In the **tight coupling**, there is only one filter, and it processes the *observations*. Remember the kinematic baseline of section 18.8: its states are the position, the clock, the ambiguities and the atmosphere, and the position is entirely unknown at every epoch, because the antenna may be anywhere. Exactly this assumption is replaced. The states get the 12 other errors of (25.12), and
the IMU predicts the position from epoch to epoch. Everything else in the filter stays as it was ([Petovello, 2003][petovello-2003]).

![Loose and tight coupling](figures/ch25-coupling.svg)

*Figure 25.3. Loose coupling (above) and tight coupling (below).*

What do we gain?

**Fewer satellites are enough.** Two satellites cannot give a position. But their two phases, with a common clock error, tell the position in one direction to millimetres, and the filter uses it.

**The ambiguities are found faster.** In chapter 17 the integers were found from the code observations and the geometry. A position that is already known to some decimetres is worth more than the codes. The program computes the probability (17.25) that the integers of a single epoch are right:

```python
from pygnsslab.positioning.lambda_ar import bootstrap_success_rate

az, el = np.radians([40, 110, 200, 290, 330, 160]), np.radians([65, 35, 40, 30, 55, 25])
u = np.column_stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)])     # directions to the satellites: east, north, up
lam, sp, sl = [0.1903, 0.2442], 0.6, 0.004                                            # L1 and L2; code and phase between rover and base


def success(n, frequencies, prior):
    """n satellites; the position was already known to `prior` metres."""
    m = 4 + frequencies * (n - 1)                                                    # position, clock, ambiguities relative to the first satellite
    M = np.diag([1 / prior**2] * 3 + [0.0] * (m - 3))                                 # normal equations
    for j in range(frequencies):
        for s in range(n):
            row = np.append(-u[s], [1.0] + [0.0] * (m - 4))
            M += np.outer(row, row) / sp**2
            if s:
                row[3 + j * (n - 1) + s] = lam[j]
            M += np.outer(row, row) / sl**2
    return bootstrap_success_rate(np.linalg.inv(M)[4:, 4:])


print("position known to              100 m    0.5 m    0.2 m   0.05 m")
for frequencies in (2, 1):
    for n in (6, 5, 4):
        print(f"frequencies {frequencies}, satellites {n}  " + "".join(f"{100 * success(n, frequencies, p):7.1f} %" for p in (100.0, 0.5, 0.2, 0.05)))
```

```text
position known to              100 m    0.5 m    0.2 m   0.05 m
frequencies 2, satellites 6    100.0 %  100.0 %  100.0 %  100.0 %
frequencies 2, satellites 5     99.9 %  100.0 %  100.0 %  100.0 %
frequencies 2, satellites 4     83.5 %   96.5 %   99.9 %  100.0 %
frequencies 1, satellites 6     21.0 %   52.4 %   86.6 %  100.0 %
frequencies 1, satellites 5      2.6 %   13.0 %   46.8 %   99.8 %
frequencies 1, satellites 4      0.2 %    1.4 %   10.0 %   91.2 %
```

With 100 m the position is practically unknown, as without an IMU. With two frequencies and many satellites there is little to gain. With four satellites, or with one frequency, the prediction decides whether the integers can be found at all. Five seconds after the satellites have vanished, a good IMU still knows the position to a decimetre (section 25.5).

**Wrong observations stand out.** Every observation can be compared with the prediction. Let $\mathbf d$ be the difference between all observations and their predictions, and $\mathbf D$ its covariance (5.18), in which the receiver clock is regarded as unknown. As in section 14.6, the standardised value

```math
w_i=\frac{(\mathbf D^{-1}\mathbf d)_i}{\sqrt{(\mathbf D^{-1})_{ii}}} \tag{25.15}
```

shows how badly the observation $i$ agrees with the prediction *and* with all others. The worst is left out, then the test is repeated. Without an IMU, a test of this kind needs more satellites than unknowns. With an IMU it works with a single pair of satellites.

There is a danger in it. If the *prediction* is wrong, all good observations contradict it. A filter that then rejects them stays wrong for ever. So the test needs a way out: if most of the phases contradict the prediction, it is the prediction that is wrong, and it must lose its weight.

**The price.** Two programs have become one that knows all about both sensors. A wrong integer is now more dangerous. It pulls the attitude and the biases with it, and the next prediction confirms the wrong position. For this reason the filter should take over integers only after they have proved themselves for some time.

There is a third step, the *deep* coupling, in which the IMU also helps the receiver to follow the signals. It is only possible inside of the receiver.

## 25.9 What else is known about a vehicle

**It stands.** At a traffic light the velocity is zero, exactly. The accelerometers and gyroscopes show this themselves: at rest their values scatter much less. This *zero velocity update* costs nothing, and it also gives the gyroscope bias, because at rest the gyroscopes show only the bias and the rotation of the Earth. A caution: on a smooth motorway or on a ship, an IMU can be nearly as quiet as at rest.

**It does not fly.** A car moves neither sideways nor upwards relative to its own axes ([Dissanayake et al., 2001][dissanayake-2001]). With $\mathbf v^{\text{body}}=\mathbf C^\top\mathbf v$

```math
v^{\text{body}}_2\approx0,\qquad v^{\text{body}}_3\approx0 . \tag{25.16}
```

These two equations are available every second, even in a tunnel. They fix the direction of the velocity, and only its size can still drift. Two details decide whether they help or do harm:

* They hold for the middle of the *rear axle*. The front of a car swings sideways in a curve. So the vector from the IMU to the rear axle is needed.
* The IMU is never mounted exactly parallel to the direction of motion. One degree is 0.2 m/s sideways at 12 m/s. The two mounting angles must be estimated as additional states.

On a slippery road or for a boat (25.16) is wrong. The user has to switch it on; a program cannot know.

## 25.10 Afterwards everything is easier

If the result is not needed during the drive, the smoother of [chapter 5](05-kalman-filter.md) also uses the later epochs. For an IMU the gain is larger than for any other method in this book. In a gap the forward filter starts well and becomes worse and worse. The smoother knows both ends. Its error is largest in the middle and disappears at both ends. For an error that grows with $t^2$ or faster,
half of the length means at most a quarter of the error, and the biases are better known too.

In the error state filter the states are set to zero after each measurement, so the smoother works on the *corrections*. With the transition matrix $\boldsymbol\Phi$ of the step from $k$ to $k+1$ and the correction $\hat{\mathbf x}_{k+1}$ that was applied there,

```math
\hat{\mathbf x}^s_k=\mathbf Q_k\boldsymbol\Phi^\top(\mathbf Q_{k+1}^-)^{-1}\left(\hat{\mathbf x}_{k+1}+\hat{\mathbf x}_{k+1}^s\right) \tag{25.17}
```

is what has to be added to the trajectory at the epoch $k$. This is (5.30) for a predicted state of zero.

## 25.11 What it gives in practice

The study `gnss_ins` of the repository contains two tests with real data. The first is a drive of 83 minutes through Austin (TEX-CUP, [Narula et al., 2020][narula-2020]) with a base station at most 3 km away and two inertial sensors: one of the class *industrial* and a cheap one of the class *consumer*. The settings of the software were chosen with this drive. Measured with pygnsslab, 4957 positions,
one per second, all smoothed:

| | within 10 cm (3D) | within 1 m | largest horizontal error |
|---|---:|---:|---:|
| satellites and base station, no IMU | 64 % | 82 % | 1488 m |
| the same, industrial IMU, loose | 76 % | 92 % | 3.4 m |
| the same, industrial IMU, tight | 92 % | 100 % | 0.5 m |
| the same, consumer IMU, tight | 82 % | 99 % | 0.7 m |
| satellites without base station (PPP), no IMU | 11 % | 72 % | 23 m |
| the same, industrial IMU, tight | 41 % | 100 % | 0.5 m |

* The IMU removes the large errors. In this it does not matter much how good the sensor is.
* The tight coupling is worth the effort. Between tall buildings a few satellites are nearly always visible, and only the tight coupling can use them.
* The reference has errors too. At three quarters of the epochs it is known to better than 3 cm, and there 99 % of the positions of the third line are within 10 cm.

For a second experiment, all observations were removed for 60 seconds every two minutes.

![Error in interruptions of 60 seconds](figures/ch25-gaps.svg)

*Figure 25.4. Measured with pygnsslab: horizontal error in 17 artificial interruptions of 60 s (median), tight coupling. The car drove 340 m in this time. The steps in the curves arise when the car stops at a light: standing still corrects velocity and position.*

The curves show the theory of this chapter. The error of the filter grows faster than the time. The vehicle constraint helps after some ten seconds. The smoother has its largest error near the middle.

The settings had been chosen with the drive that is shown here, so these numbers are optimistic. The second test is therefore more important: six drives through Tokyo and Nagoya from an open data set ([Suzuki, PPC-Dataset](https://github.com/taroz/PPC-Dataset)), processed with the settings as they were. 46 km, 11 746 positions, an IMU of the class *industrial*, all smoothed:

| | within 10 cm (3D) | within 1 m | ambiguities fixed |
|---|---:|---:|---:|
| Tokyo, base station at most 5.7 km away, no IMU | 45 % | 72 % | 50 % |
| the same, with IMU, tight | 74 % | 97 % | 79 % |
| Nagoya, base station 7 to 10 km away, no IMU | 3 % | 58 % | 5 % |
| the same, with IMU, tight | 6 % | 65 % | 11 % |

* In Tokyo the gain is as in Austin.
* In Nagoya the ambiguities are rarely found. Over 7 to 10 km the ionosphere is less well known (section 18.9), and between the buildings few satellites stay visible long enough. Without integers the position depends on the code observations. The IMU makes the trajectory smooth and closes the gaps, but it cannot tell when the few remaining satellites are wrong together: on one drive the
  height was wrong by 3 to 4 m for five minutes, while the filter stated a standard deviation of 0.2 m. Reflected signals are the most likely reason.
* The data are not the only reason. RTKLIB-EX, another open program, with settings that its authors made for these drives, resolves the ambiguities for 87 % of the epochs in Nagoya without an IMU
  ([comparison](../studies/other_software/README.md)). It uses all five epochs per second of the receiver in the car and more frequencies, and leaves out weak signals. With one epoch per second, as here, it is 58 %.

> An IMU knows how the vehicle has moved. Where it is, only the satellites can tell.

The data also taught a lesson about descriptions. The axes of the IMU, the lever arm of three drives and the point to which the velocities of the reference belong were described wrongly. All three errors were found with the tools of this chapter: the specific force at rest, the angular rates in curves, and the swinging of the antenna (exercise 25.6).

## 25.12 Common mistakes

* **Axes and signs.** Every manufacturer chooses its own axes. At rest the third accelerometer of this chapter must show $-9.8$ m/s². If it shows $+9.8$, the axes point up. In a curve to the right the third gyroscope must be positive.
* **Two clocks.** The record of the IMU often has UTC, the satellites GPS time, and 18 seconds between them make every result useless. Even 10 ms are 12 cm at 12 m/s.
* **A lever arm to the wrong point**, for instance to the lower edge of the antenna, or with the wrong sign.
* **To take the noise from the data sheet.** The filter then trusts the IMU too much and rejects good satellites.
* **To compare with a reference that belongs to another point** of the vehicle. The difference turns with the vehicle and looks like an error of the attitude.
* **To judge the attitude by the difference to the reference** without removing a constant part. Two sensors are never mounted in parallel.
* **To use the vehicle constraint for something that is not a car.**
* **To call a filter with an IMU "accurate"** because its trajectory is smooth. It is always smooth, also when it is wrong.

## Summary

* An IMU measures the angular rate and the specific force (25.1), not the acceleration. Gravity must be added from a model, in the right direction.
* The attitude is integrated from the rates, with a correction because rotations do not commute (25.5). Velocity and position follow from (25.6).
* The errors grow with $t^2$ (accelerometer bias) and $t^3$ (gyroscope bias). A cheap IMU is good for seconds, an expensive one for minutes.
* Roll and pitch are given by gravity. The heading needs acceleration in the horizontal plane: (25.10) and (25.11).
* The filter estimates the errors of the trajectory (25.12). The satellites correct the attitude and the biases through the covariances (25.13).
* Loose coupling uses positions. Tight coupling uses observations: it profits from single satellites, finds the ambiguities faster, and recognises wrong observations (25.15).
* A standing vehicle and the wheels of a car give further equations.
* The smoother removes most of the error in gaps (25.17).

## Exercises

**25.1** An IMU lies still. It shows $\mathbf f=(0.17, 0.51, -9.79)$ m/s² (forward, right, down). Compute roll and pitch. How large are their errors if the biases of the accelerometers are 1 mg?

**25.2** A train is driving with 80 m/s to the north at the latitude 41°. How large is the Coriolis term of (25.6), and in which direction does it act? Which position error would arise in 60 s if it were forgotten?

**25.3** Derive (25.9). Hint: the noise during a short time $ds$ at the time $s$ changes the velocity (or the angle) by a random value with the variance $N^2ds$. What does this change contribute to the position at the time $t$?

**25.4** A tunnel is 1 km long and a car drives through it with 20 m/s. Use the formulas of section 25.5. Which class of sensors is needed to leave the tunnel with an error below 2 m, without any other information? Which one is enough for 3 m if the data are smoothed afterwards? Assume that each direction then has to bridge half of the gap.

**25.5** A vehicle drives straight ahead with 15 m/s, and its heading in the filter is wrong by 1°. (a) Why do the satellites not notice it? (b) It brakes with 2 m/s² for three seconds. How large is the velocity error across the direction of motion afterwards? Is it visible with a velocity from Doppler observations of 3 cm/s?

**25.6** The lever arm was entered 10 cm too short in the forward direction. By how much, and in which direction, is the computed position of the IMU wrong when the vehicle drives north, and when it drives east? What does the filter notice when the vehicle turns, and what could one estimate from it?

**25.7** (computer) In the program of section 25.7, let the vehicle drive without curves. What happens to the heading and to the biases? How large is the position error after 60 s without satellites?

**25.8** (computer) Add the smoother (25.17) to the program. Compare the largest error in the gap with that of the filter.

## Where this is used

* `io/imu.py`: `read_imu` reads a table and turns its axes into forward, right, down (`axes="y -x z"`).
* `inertial/strapdown.py`: `increments` contains the coning and sculling corrections of sections 25.3 and 25.4, `advance` one step of (25.6), `gravity` the formula with $J_2$.
* `inertial/sensors.py`: `GRADES` contains the classes of section 25.5 and `allan_deviation` the curve of figure 25.1.
* `inertial/alignment.py`: `align` solves (25.11).
* `inertial/navigator.py`: the transition matrix (25.13) and the equations (25.14) and (25.16), and those of the standing vehicle.
* `inertial/coupled.py`: `gnss_ins`, the loose coupling with the smoother (25.17). Positions that differ too much from the prediction get a smaller weight.
* `inertial/tight.py`: `InertialMotion`, the tight coupling. It is passed to the engines as `relative(..., motion=...)` or `ppp(..., motion=...)`. The test (25.15) has the limit 4.5. The filter goes on with the integers after they have been fixed for 10 seconds.
* `pipeline.ins_files` and the command `pygnsslab ins` do everything from the files to the trajectory.

## Further reading

* [Groves (2013)][groves-2013], the comprehensive textbook on the combination of satellites with inertial and other sensors.
* [Farrell and Barth (1999)][farrell-barth-1999], the derivation of the error equations.
* [Savage (1998a)][savage-1998a] and [Savage (1998b)][savage-1998b], attitude, velocity and position from the measurements of strapped-down sensors.
* [Petovello (2003)][petovello-2003], a tight coupling with integer ambiguities, in every detail.
* [El-Sheimy et al. (2008)][el-sheimy-2008], the Allan deviation of inertial sensors.

[dissanayake-2001]: appendix-e-bibliography.md#dissanayake-2001
[el-sheimy-2008]: appendix-e-bibliography.md#el-sheimy-2008
[farrell-barth-1999]: appendix-e-bibliography.md#farrell-barth-1999
[groves-2013]: appendix-e-bibliography.md#groves-2013
[narula-2020]: appendix-e-bibliography.md#narula-2020
[petovello-2003]: appendix-e-bibliography.md#petovello-2003
[savage-1998a]: appendix-e-bibliography.md#savage-1998a
[savage-1998b]: appendix-e-bibliography.md#savage-1998b
[wahba-1965]: appendix-e-bibliography.md#wahba-1965
[wu-pan-2013]: appendix-e-bibliography.md#wu-pan-2013
