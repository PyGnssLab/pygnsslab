# GNSS from the ground up

The theory of satellite positioning, from the first principle to integer ambiguities, for readers who start
from zero.

This book explains the theory. It is independent of the documentation of the software: you can read it without ever
installing pygnsslab, and what it teaches is valid for every GNSS program. It covers everything that pygnsslab
computes, so that whoever has read it can follow every step of the software, judge its results
and change it. Each chapter ends with a short box that says where its content is used.

**What you need to know beforehand:** school mathematics and the willingness to calculate. Vectors, matrices,
derivatives and the little statistics that is needed are explained in [appendix A](appendix-a-mathematics.md); go
there whenever a symbol is unfamiliar. No knowledge of geodesy, electronics or programming is assumed.

**Sources.** A citation in the text, such as ([Marini, 1972][marini-1972]), leads to its entry in the [bibliography](appendix-e-bibliography.md), and the entry
names all sections that use the work. Statements without a citation are derived in the book, computed in its examples or measured with
pygnsslab; in the last case the study is named.

## Contents

**Part I. Foundations**

1. [Positioning with satellites: the idea](01-the-idea.md)
2. [Time](02-time.md)
3. [Coordinates and reference frames](03-coordinates.md)
4. [Least squares](04-least-squares.md)
5. [Filtering and smoothing](05-kalman-filter.md)

**Part II. Satellites and signals**

6. [Signals and observations](06-signals.md)
7. [Where the satellites are](07-orbits.md)
8. [Observation equations and combinations](08-observation-equations.md)

**Part III. What disturbs the signal**

9. [The troposphere](09-troposphere.md)
10. [The ionosphere](10-ionosphere.md)
11. [Antennas, attitude, wind-up and multipath](11-antennas.md)
12. [The Earth is not rigid: tides and loading](12-tides.md)

**Part IV. Positioning**

13. [Single point positioning and velocity](13-single-point-positioning.md)
14. [Cycle slips, clock jumps and outliers](14-data-quality.md)
15. [Precise point positioning](15-precise-point-positioning.md)
16. [Uncombined processing and one frequency](16-uncombined-ppp.md)
17. [Integer ambiguities](17-integer-ambiguities.md)
18. [Baselines](18-baselines.md)
19. [Integer ambiguities in PPP](19-ppp-ar.md)
20. [GLONASS and other special cases](20-glonass.md)
21. [Network RTK](21-network-rtk.md)
22. [Adjustment of networks](22-network-adjustment.md)

**Part V. What else the data tell**

23. [Water vapour and electron content](23-atmosphere-sounding.md)
24. [Coordinates over the years](24-time-series.md)

**Part VI. Together with other sensors**

25. [Satellites and inertial sensors](25-inertial-sensors.md)

**Appendices**

* A. [Mathematical toolbox](appendix-a-mathematics.md)
* B. [Constants, frequencies and orders of magnitude](appendix-b-constants.md)
* C. [Glossary](appendix-c-glossary.md)
* D. [Solutions to the exercises](appendix-d-solutions.md)
* E. [Bibliography](appendix-e-bibliography.md)

## How to read it

* **From zero:** in order. Every chapter uses only what the ones before have introduced.
* **You know surveying or statistics:** skim chapters 1 to 4 for the notation, read 5 to 8, then
  what interests you.
* **You want one method:** start with its chapter; the first lines say which others it builds on.

Every chapter has the same form: the question it answers, the explanation with all steps of the derivations, numbers
worked through by hand or with a few lines of Python, a summary, exercises (solutions in appendix D), and where the
content is used in pygnsslab.

The Python examples need only NumPy (version 2.0 or newer) unless they say otherwise. The numbers printed below them are not typed by hand: a
test runs every example and compares its output (`python theory/check_examples.py`).

## Notation

The same symbol means the same thing in all chapters.

| symbol | meaning | unit |
|---|---|---|
| $c$ | speed of light in vacuum, 299 792 458 | m/s |
| $s$ (above), $r$ (below), $j$ (below) | satellite, receiver, frequency, as in $P^s_{r,j}$; left out where clear | |
| $\mathbf r_r,\ \mathbf r^s$ | position of receiver and satellite | m |
| $\rho$ | geometric distance between receiver (at reception) and satellite (at emission) | m |
| $\mathbf u$ | unit vector from the receiver to the satellite | |
| $E,\ z=90^\circ-E,\ \alpha$ | elevation, zenith angle, azimuth (clockwise from north) of the satellite | rad |
| $\varphi,\ \lambda_g,\ h$ | geodetic latitude, longitude, ellipsoidal height | rad, m |
| $f_j,\ \lambda_j=c/f_j$ | carrier frequency and wavelength | Hz, m |
| $\mu_j=(f_1/f_j)^2$ | ratio of the ionospheric delays on frequency $j$ and 1 | |
| $P_j$ | code observation (pseudorange) | m |
| $\phi_j,\ L_j=\lambda_j\phi_j$ | phase observation in cycles and in metres | cycles, m |
| $D_j$ | Doppler observation | Hz |
| $dt_r,\ dt^s$ | clock error of receiver and satellite (positive: clock is ahead) | s |
| $T$ | tropospheric delay in the direction of the satellite | m |
| $I$ | ionospheric delay of the code on the first frequency ($I>0$); the phase is advanced by the same amount | m |
| $N_j$ | integer ambiguity | cycles |
| $A_j$ | ambiguity as estimated: $\lambda_j N_j$ plus phase biases | m |
| $b_{r,j},\ b^s_j$ | code biases of receiver and satellite | m |
| $\beta_{r,j},\ \beta^s_j$ | phase biases of receiver and satellite | m |
| $\omega$ | phase wind-up | cycles |
| $\varepsilon$ | noise and multipath | |
| $\mathbf y$ | vector of observations | |
| $\mathbf x$ | vector of unknowns (state) | |
| $\mathbf A$ | design matrix, $\partial\mathbf y/\partial\mathbf x$ | |
| $\mathbf R$ | covariance matrix of the observations; weight matrix $\mathbf W=\mathbf R^{-1}$ | |
| $\mathbf Q$ | covariance matrix of estimated quantities, e.g. $\mathbf Q_{\hat x}$ | |
| $\boldsymbol\Phi,\ \mathbf S$ | transition matrix and covariance of the process noise of a filter | |
| $\mathbf K$ | gain matrix of a filter | |
| $\hat{\ },\ \check{\ }$ | estimated by least squares (*float*), and with integers *fixed*: $\hat{\mathbf x}$, $\check{\mathbf x}$ | |
| $\hat{\mathbf v}=\mathbf y-\mathbf A\hat{\mathbf x}$ | residuals | |
| $\sigma,\ \sigma_0^2$ | standard deviation, variance factor | |

Vectors are small bold letters, matrices capital bold letters. Differences between two receivers are written $\Delta$,
between two satellites $\nabla$, and both $\nabla\Delta$. Times that are counted from the beginning of the GPS week
are *seconds of week*.

[marini-1972]: appendix-e-bibliography.md#marini-1972
