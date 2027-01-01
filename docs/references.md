# References

Which publication, standard or data set stands behind which part of pygnsslab. If you use
the software for a publication, please cite the methods you relied on, and the providers of the
data and products (last table).

How this list is kept:

* Every entry was looked up in December 2026 on the pages of the publisher, the institution
  or a library catalogue. Older conference papers without such a page (Melbourne 1985,
  Wübbena 1985, Schaer et al. 1998) were checked against the reference lists of later
  publications. What could not be confirmed is not listed.
* A source is given where a formula, a constant or a method was taken from it, or where it
  introduced the method. It does not mean that the implementation reproduces the
  publication in every detail; simplifications are described in the module and in the guide.
* Settings that come from our own measurements are marked as such below, with the study that
  can be repeated.

## Sources by module

### Time, coordinates, reference frames

| module | method | sources |
|---|---|---|
| `gtime` | sidereal time (IAU 1982) | Aoki et al. (1982) |
| `coords` | geodetic and local coordinates: elementary geometry on the WGS 84 ellipsoid | none needed |
| `constants` | physical constants of the constellations | IS-GPS-200, Galileo OS SIS ICD, BeiDou ICD, GLONASS ICD, IS-QZSS-PNT, NavIC ICD |
| `gnss` | signals, frequencies, observation codes | Romero (2020), Gini and Hauschild (2024) |
| `frames` | ITRF2020 and its relation to the earlier frames | Altamimi et al. (2023a) |
|  | relation of ITRF and ETRF | Altamimi and Collilieux (2024) |
|  | transformation parameters (codes in the source) | EPSG |
|  | motion of the tectonic plates | Altamimi et al. (2023b) |
| `projection` | Transverse Mercator, Krüger's series | Karney (2011), Krüger (1912) |
| `geoid` | global model EGM2008 | Pavlis et al. (2012) |
|  | grids of the global models, check values | GeographicLib |
|  | file format of national models | ISG format |
|  | interpolation | Keys (1981) |

### Orbits and clocks

| module | method | sources |
|---|---|---|
| `orbits.broadcast` | user algorithms of the interface control documents | IS-GPS-200, IS-GPS-705, Galileo OS SIS ICD, BeiDou ICD, GLONASS ICD, IS-QZSS-PNT, NavIC ICD |
| `orbits.precise` | interpolation of orbits and clocks, relativistic correction | Schenewerk (2003), Kouba (2015) |
| `orbits.sunmoon` | positions of Sun and Moon (section 3.3.2) | Montenbruck and Gill (2000) |

### Models

| module | method | sources |
|---|---|---|
| `models.troposphere` | zenith delays | Saastamoinen (1972), Davis et al. (1985) |
|  | mapping functions | Marini (1972), Niell (1996) |
|  | gradients | Chen and Herring (1997) |
| `models.gpt` | GPT2w, GPT3 | Böhm et al. (2015), Landskron and Böhm (2018a) |
|  | Vienna Mapping Function 1 | Boehm et al. (2006) |
|  | wet delay from vapour pressure, refractivity constants | Askne and Nordius (1987), Thayer (1974) |
| `models.vmf3` | VMF3 and gradients | Landskron and Böhm (2018a), Landskron and Böhm (2018b) |
|  | reduction of the grid values to the station height | Kouba (2008) |
| `models.ionosphere` | broadcast model | Klobuchar (1987), IS-GPS-200 |
|  | single-layer model | Schaer (1999) |
|  | second-order effect | Bassiri and Hajj (1993), Petit and Luzum (2010), Hernández-Pajares et al. (2007), Fritsche et al. (2005) |
| `models.geomagnetic` | IGRF-14 | IAGA (2024), Beggan et al. (2026) |
|  | evaluation of the potential (section 3.2 of the book) | Cunningham (1970), Montenbruck and Gill (2000) |
| `models.tides` | solid Earth tides, pole tide, ocean loading (chapter 7) | Petit and Luzum (2010), Mathews et al. (1997) |
|  | ocean loading coefficients | Scherneck (1991), Bos and Scherneck (2013), Bos and Scherneck, loading provider, Lyard et al. (2021) |
| `models.satellite` | phase wind-up | Wu et al. (1993) |
|  | attitude | Montenbruck et al. (2015) |
|  | relativistic delay | Petit and Luzum (2010) |
| `models.beidou` | code variations of BeiDou-2 | Wanninger and Beer (2015), Guo et al. (2016) |

### Preparation of the observations

| module | method | sources |
|---|---|---|
| `preprocess.cycle_slip` | geometry-free and Melbourne-Wübbena combination | Blewitt (1990), Melbourne (1985), Wübbena (1985) |
| `preprocess.phase_levels` | slips with known orbits and clocks: means of the wide lane before and after | Blewitt (1990), Cai et al. (2013) |
| `preprocess.quality` | code multipath, completeness | Estey and Meertens (1999) |

### Positioning

| module | method | sources |
|---|---|---|
| `positioning.spp` | single point positioning, with a global ionosphere map | IS-GPS-200, Øvstedal (2002) |
|  | `outlier_test="redundancy"`: standardised residuals; that nothing is removed if two satellites explain the misfit is our own rule, tested in [single_point](../studies/single_point/README.md) | Baarda (1968) |
| `positioning.ppp` | precise point positioning | Zumberge et al. (1997), Kouba and Héroux (2001) |
|  | Kalman filter and smoother | Kalman (1960), Rauch et al. (1965) |
| `positioning.realistic` | standard deviation of a static position with errors that last; the model and its numbers are our own (below) | Schön and Brunner (2008) |
| `positioning.ambiguity` | integer ambiguities in PPP | Ge et al. (2008), Laurichesse et al. (2009), Collins et al. (2010), Schaer et al. (2021) |
|  | wide-lane ambiguities | Melbourne (1985), Wübbena (1985) |
| `positioning.lambda_ar` | integer least squares | Teunissen (1995), Chang et al. (2005), Teunissen (1999) |
|  | success rate, ratio test | Teunissen (1998), Verhagen and Teunissen (2013) |
| `positioning.ppp_uc` | uncombined observations | Schönemann et al. (2011), Odijk et al. (2016) |
|  | three frequencies, phase biases of all frequencies | Geng and Bock (2013), Geng et al. (2022a), Geng et al. (2022b) |
|  | L5 of GPS Block IIF | Montenbruck et al. (2012) |
|  | one frequency: code and phase combined (GRAPHIC), ionosphere map with an estimated residual delay | Yunck (1993), Yunck (1996), Shi et al. (2012) |
| `positioning.weighting` | code-minus-carrier combination; the weights are our own measurement (below) | Estey and Meertens (1999) |
| `positioning.attitude` | integers with a known distance of the antennas | Teunissen (2006), Teunissen (2010) |
| `positioning.relative` | integer ambiguities, ionosphere weighted with the baseline length | Teunissen (1995), Schaffrin and Bock (1988), Odijk and Teunissen (2008) |
|  | one frequency with two constellations | Odolinski and Teunissen (2017) |
|  | smoother | Rauch et al. (1965) |
| `positioning.motion` | motion of a rover without sensors, test of the observations against the prediction | Singer (1970), Baarda (1968) |
| `positioning.base_epochs` | observations of the base station between its epochs: interpolation of what the known geometry leaves; our own test in [high_rate](../studies/high_rate/README.md) | none needed |
| `positioning.glonass` | inter-frequency biases | Wanninger (2012), Sleewaegen et al. (2012), Banville et al. (2013) |
| `positioning.glonass_bias` | satellite phase biases from a network | Ge et al. (2008), Geng and Bock (2016) |
| `positioning.network` | linear combination of the reference stations | Han and Rizos (1996) |
|  | VRS, FKP, MAC | Landau et al. (2002), Wübbena et al. (2001), Euler et al. (2001) |
| `positioning.velocity` | velocity from Doppler | Kaplan and Hegarty (2017), Wieser (2007) |
| `positioning.adjustment` | least-squares adjustment | Koch (1999), Ghilani (2017) |
|  | tests for outliers | Baarda (1968), Pope (1976) |
|  | approximations of the chi-square and Student distributions | Wilson and Hilferty (1931), Wallace (1959), Brophy (1987) |

### Inertial navigation

| module | method | sources |
|---|---|---|
| `inertial.strapdown` | attitude, velocity and position from the sums of the measurements, coning and sculling | Savage (1998a), Savage (1998b), Groves (2013) |
| `inertial.sensors` | error models, Allan deviation | El-Sheimy et al. (2008), Groves (2013) |
| `inertial.alignment` | attitude from two sets of vectors | Wahba (1965) |
|  | velocity changes of GNSS and IMU as such vectors | Wu and Pan (2013) |
| `inertial.navigator` | errors of the trajectory and their development | Farrell and Barth (1999), Groves (2013) |
|  | motion constraints of a car | Dissanayake et al. (2001) |
| `inertial.coupled` | loose coupling | Groves (2013) |
|  | smoother | Rauch et al. (1965) |
| `inertial.tight` | an IMU in the filter that resolves the ambiguities | Petovello (2003), Groves (2013) |
|  | tests of the observations | Baarda (1968) |
| `inertial.simulation` | the strapdown equations backwards | Groves (2013) |

### Atmosphere and time series

| module | method | sources |
|---|---|---|
| `atmosphere.water_vapour` | water vapour from the wet delay | Bevis et al. (1992), Bevis et al. (1994), Saastamoinen (1972) |
|  | refractivity constants | Thayer (1974), Rüeger (2002), Bevis et al. (1994) |
|  | weather model used for the validation | Hersbach et al. (2020) |
| `atmosphere.ionosphere` | rate of TEC index | Pi et al. (1997) |
|  | electron content, mapping function of CODE | Schaer (1999), Dach et al. (2015), Hernández-Pajares et al. (2009) |
| `atmosphere.gradients` | change of the delay over the way of the pierce point; our own procedure, tested in [city_integers](../studies/city_integers/README.md) | single-layer model: Schaer (1999) |
| `timeseries` | motion model | Blewitt and Lavallée (2002) |
|  | noise and uncertainty of velocities | Zhang et al. (1997), Williams (2003), Hosking (1981), Bos et al. (2008) |
|  | robust velocity | Blewitt et al. (2016) |

### File formats

| module | method | sources |
|---|---|---|
| `io.rinex_obs` | RINEX observation | Gurtner and Estey (2007), Romero (2020), Gini and Hauschild (2024) |
| `io.rinex_writer` | RINEX 3 | Romero (2020) |
| `io.rinex_nav` | RINEX navigation | Gurtner and Estey (2007), Romero (2020), Gini and Hauschild (2024) |
| `io.rinex_met` | RINEX meteorological | Gurtner and Estey (2007), Romero (2020), Gini and Hauschild (2024) |
| `io.rinex_clk` | RINEX clock | Ray et al. (2017) |
| `io.hatanaka` | compact RINEX | Hatanaka (2008) |
| `io.imu` | tables of IMU measurements: no standard exists | none needed |
| `io.sp3` | SP3 | Hilla (2016) |
| `io.antex` | ANTEX | Rothacher and Schmid (2010) |
| `io.bias` | SINEX_BIAS | Schaer (2018) |
| `io.sinex` | SINEX (read and write), SINEX_TRO | Rothacher and Thaller (2006), Pacione and Douša (2020) |
| `io.ionex` | IONEX | Schaer et al. (1998) |
| `io.orbex` | ORBEX | Loyer et al. (2021) |
| `io.erp` | Earth rotation parameters | IGS Mail 1943 |
| `io.blq` | ocean loading coefficients | Bos and Scherneck, loading provider |
| `io.geo` | GeoJSON, KML, GPX | Butler et al. (2016), OGC 12-007r2, GPX 1.1 |

### Data, products and test data

| module | method | sources |
|---|---|---|
| `download` | International GNSS Service | Johnston et al. (2017) |
|  | products of CODE | Dach et al. (2026) |
|  | products of Wuhan University | Geng et al. (2022a) |
|  | troposphere data of TU Wien | VMF Data Server |
| `studies` | moving receiver, low-cost receivers | Borio et al. (2026), Marut (2022) |

## Settings from our own measurements

These values are not from the literature. They were chosen on some stations and days and, where
the table says so, confirmed on others.

| setting | value | where it comes from |
|---|---|---|
| relative size of the code errors by signal, `positioning.weighting` | `SIGNAL_FACTORS` | four stations, [ppp_ar_convergence](../studies/ppp_ar_convergence/README.md) |
| acceptance rules of `ARConfig.fast()` and `UCPPPConfig.fast()` | see class | benchmark with separate stations and days for choice and confirmation, [ppp_ar_convergence](../studies/ppp_ar_convergence/README.md) |
| rejection of integers far from the float solution, `ARConfig.max_misfit` | 200 in PPP | the same study |
| noise of the slant ionospheric delay, `UCPPPConfig.iono_noise` | 0.02 m/√s | height and north component of static solutions, [changelog](../CHANGELOG.md) of version 0.4.0 |
| ionosphere of single-frequency PPP, `map_correlation_time`, `map_offset_sigma`, `map_offset_noise`; slip threshold `SlipConfig.single_threshold` | 3600 s, 3 TECU, 0.5 TECU/√h; 0.07 m | six stations on two days, confirmed on eight others, [single_frequency](../studies/single_frequency/README.md) |
| realistic standard deviation of static PPP, `positioning.realistic.ErrorModel`: `correlation_time`, `slow`, `slow_time`, `longest` | 150 s; 2.1, 3.4 and 6.4 mm; 11 h; 24 h | 39 station-days, confirmed on 45 others, not for the uncombined engine, [static_sigma](../studies/static_sigma/README.md) |
| slip detector "ionosphere-free": `SlipConfig.level_min`, `level_max`, `level_sigma`, `wide_lane_min`, `wide_lane_sigma`, `wide_lane_window` | 0.07 m, 0.15 m, 5; 0.6 cycles, 5, 450 s | 25 station-days with a disturbed ionosphere, confirmed on 26 others, [cycle_slips](../studies/cycle_slips/README.md#geomagnetic-storms) |
| scale of the hydrostatic delay for water vapour with VMF3 | 1.0011 | 20 stations, [atmosphere](../studies/atmosphere/README.md); equal to the ratio of the constants of Rüeger (2002) and Thayer (1974) |
| weight of the code of a moving antenna, `RelativeConfig` in kinematic mode | 1 m | one vehicle drive, README, "Moving receivers" |
| ionosphere of baselines, `RelativeConfig.iono_sigma_ppm` | 3 ppm | baselines of two active days, README, "Baselines" |
| the same measured with the base station, `iono_sigma_ppm="auto"`: `iono_auto_factor`, `iono_auto_range` | 2; 0.3 to 9 ppm | six baselines of stations on three days, one with a geomagnetic storm, and two drives, [city_integers](../studies/city_integers/README.md) |
| zenith delay difference, `zwd_sigma=None`, `zenith_delay_sigma` | 3 mm + 0.7 mm/km + 0.03 mm per metre of height difference | troposphere of CODE at neighbouring stations on eight days, the same study |
| epochs with common errors, `error_correlation_time` (default 0) | 5 s | drives through Austin and Warsaw, confirmed in Tokyo, not in Nagoya, [high_rate](../studies/high_rate/README.md) |
| motion model, `MotionConfig`: `acceleration`, `acceleration_time`, `velocity_floor` | 1.5 and 0.3 m/s², 3 s, 0.5 m/s | our choice for a car (twice the acceleration gave the same result); `velocity_floor` from the drives through Austin and Warsaw, [city_integers](../studies/city_integers/README.md) |
| going on with the integers, `RelativeConfig.hold_time` (off by default), `hold_sigma` | 30 s, 3 mm | the same two drives |
| the same with one frequency and ionosphere maps, `RelativeConfig.single` | 1.5 ppm | nine baselines on two days and eight low-cost receivers, `studies/single_frequency_baselines` |
| test of the observations against the prediction of an IMU, `InsConfig.screen_sigma` | 4.5 standard deviations | one drive through Austin, `studies/gnss_ins` |
| integers that the filter goes on with, `InsConfig.hold_time`, `hold_sigma` | 10 s, 3 mm | the same drive |
| classes of inertial sensors, `inertial.sensors.GRADES` | see there | our choice, larger than the values of data sheets; two sensors in the same drive |

## Bibliography

* Altamimi Z, Collilieux X (2024) EUREF Technical Note 1: Relationship and Transformation between the International and the European Terrestrial Reference Systems. Release March 4, 2024, IGN France. <http://etrs89.ensg.ign.fr/pub/EUREF-TN-1-Mar-04-2024.pdf>
* Altamimi Z, Métivier L, Rebischung P, Collilieux X, Chanard K, Barnéoud J (2023b) ITRF2020 Plate Motion Model. Geophys Res Lett 50(24):e2023GL106373. [doi:10.1029/2023GL106373](https://doi.org/10.1029/2023GL106373)
* Altamimi Z, Rebischung P, Collilieux X, Métivier L, Chanard K (2023a) ITRF2020: an augmented reference frame refining the modeling of nonlinear station motions. J Geod 97:47. [doi:10.1007/s00190-023-01738-w](https://doi.org/10.1007/s00190-023-01738-w)
* Aoki S, Guinot B, Kaplan GH, Kinoshita H, McCarthy DD, Seidelmann PK (1982) The new definition of Universal Time. Astron Astrophys 105:359-361. <https://ui.adsabs.harvard.edu/abs/1982A&A...105..359A/abstract>
* Askne J, Nordius H (1987) Estimation of tropospheric delay for microwaves from surface weather data. Radio Science 22(3):379-386. [doi:10.1029/RS022i003p00379](https://doi.org/10.1029/RS022i003p00379)
* Baarda W (1968) A testing procedure for use in geodetic networks. Netherlands Geodetic Commission, Publications on Geodesy, New Series 2(5), Delft. [doi:10.54419/t8w4sg](https://doi.org/10.54419/t8w4sg)
* Banville S, Collins P, Lahaye F (2013) GLONASS ambiguity resolution of mixed receiver types without external calibration. GPS Solutions 17(3):275-282. [doi:10.1007/s10291-013-0319-7](https://doi.org/10.1007/s10291-013-0319-7)
* Bassiri S, Hajj GA (1993) Higher-order ionospheric effects on the global positioning system observables and means of modeling them. Manuscripta Geodaetica 18:280-289. [doi:10.1007/BF03655319](https://doi.org/10.1007/BF03655319)
* Beggan CD, Kloss C, Amblard P, et al. (2026) International geomagnetic reference field: the fourteenth generation. Earth Planets Space 78:127. [doi:10.1186/s40623-025-02360-0](https://doi.org/10.1186/s40623-025-02360-0)
* Bevis M, Businger S, Chiswell S, Herring TA, Anthes RA, Rocken C, Ware RH (1994) GPS meteorology: Mapping zenith wet delays onto precipitable water. J Appl Meteorol 33(3):379-386. [doi:10.1175/1520-0450(1994)033&lt;0379:GMMZWD&gt;2.0.CO;2](https://doi.org/10.1175/1520-0450%281994%29033%3C0379:GMMZWD%3E2.0.CO;2)
* Bevis M, Businger S, Herring TA, Rocken C, Anthes RA, Ware RH (1992) GPS meteorology: Remote sensing of atmospheric water vapor using the Global Positioning System. J Geophys Res 97(D14):15787-15801. [doi:10.1029/92JD01517](https://doi.org/10.1029/92JD01517)
* Blewitt G (1990) An automatic editing algorithm for GPS data. Geophys Res Lett 17(3):199-202. [doi:10.1029/GL017i003p00199](https://doi.org/10.1029/GL017i003p00199)
* Blewitt G, Kreemer C, Hammond WC, Gazeaux J (2016) MIDAS robust trend estimator for accurate GPS station velocities without step detection. J Geophys Res Solid Earth 121:2054-2068. [doi:10.1002/2015JB012552](https://doi.org/10.1002/2015JB012552)
* Blewitt G, Lavallée D (2002) Effect of annual signals on geodetic velocity. J Geophys Res 107(B7):2145. [doi:10.1029/2001JB000570](https://doi.org/10.1029/2001JB000570)
* Boehm J, Werl B, Schuh H (2006) Troposphere mapping functions for GPS and very long baseline interferometry from European Centre for Medium-Range Weather Forecasts operational analysis data. J Geophys Res 111:B02406. [doi:10.1029/2005JB003629](https://doi.org/10.1029/2005JB003629)
* Böhm J, Möller G, Schindelegger M, Pain G, Weber R (2015) Development of an improved empirical model for slant delays in the troposphere (GPT2w). GPS Solutions 19(3):433-441. [doi:10.1007/s10291-014-0403-7](https://doi.org/10.1007/s10291-014-0403-7)
* Borio D, Węzka K, Susi M (2026) Multi-constellation, multi-frequency GNSS observations from a kinematic receiver and a static reference station. Zenodo [data set]. [doi:10.5281/zenodo.19347614](https://doi.org/10.5281/zenodo.19347614)
* Bos MS, Fernandes RMS, Williams SDP, Bastos L (2008) Fast error analysis of continuous GPS observations. J Geod 82(3):157-166. [doi:10.1007/s00190-007-0165-x](https://doi.org/10.1007/s00190-007-0165-x)
* Bos MS, Scherneck HG (2013) Computation of Green's functions for ocean tide loading. In: Xu G (ed) Sciences of Geodesy - II, Springer, 1-52. [doi:10.1007/978-3-642-28000-9_1](https://doi.org/10.1007/978-3-642-28000-9_1)
* Bos MS, Scherneck HG, Free ocean tide loading provider. Onsala Space Observatory, Chalmers University of Technology. <https://barre.oso.chalmers.se/loading/>
* Brophy AL (1987) Efficient estimation of probabilities in the t distribution. Behav Res Methods Instrum Comput 19(5):462-466. [doi:10.3758/BF03205616](https://doi.org/10.3758/BF03205616)
* Butler H, Daly M, Doyle A, Gillies S, Hagen S, Schaub T (2016) The GeoJSON Format. RFC 7946, IETF. <https://www.rfc-editor.org/info/rfc7946/>
* Cabinet Office (Japan), Quasi-Zenith Satellite System Interface Specification, Satellite Positioning, Navigation and Timing Service (IS-QZSS-PNT-006), 2024. <https://qzss.go.jp/en/technical/ps-is-qzss/ps-is-qzss.html>
* Cai C, Liu Z, Xia P, Dai W (2013) Cycle slip detection and repair for undifferenced GPS observations under high ionospheric activity. GPS Solutions 17:247-260. [doi:10.1007/s10291-012-0275-7](https://doi.org/10.1007/s10291-012-0275-7)
* Chang XW, Yang X, Zhou T (2005) MLAMBDA: a modified LAMBDA method for integer least-squares estimation. J Geod 79:552-565. [doi:10.1007/s00190-005-0004-x](https://doi.org/10.1007/s00190-005-0004-x)
* Chen G, Herring TA (1997) Effects of atmospheric azimuthal asymmetry on the analysis of space geodetic data. J Geophys Res 102(B9):20489-20502. [doi:10.1029/97JB01739](https://doi.org/10.1029/97JB01739)
* China Satellite Navigation Office, BeiDou Navigation Satellite System Signal In Space Interface Control Document, Open Service Signals B1I (version 3.0, 2019), B3I (1.0, 2018), B1C (1.0, 2017), B2a (1.0, 2017), B2b (1.0, 2020). <http://en.beidou.gov.cn/SYSTEMS/ICD/>
* Collins P, Bisnath S, Lahaye F, Héroux P (2010) Undifferenced GPS ambiguity resolution using the decoupled clock model and ambiguity datum fixing. Navigation 57(2):123-135. [doi:10.1002/j.2161-4296.2010.tb01772.x](https://doi.org/10.1002/j.2161-4296.2010.tb01772.x)
* Cunningham LE (1970) On the computation of the spherical harmonic terms needed during the numerical integration of the orbital motion of an artificial satellite. Celestial Mechanics 2:207-216. [doi:10.1007/BF01229495](https://doi.org/10.1007/BF01229495)
* Dach R, Lutz S, Walser P, Fridez P (eds) (2015) Bernese GNSS Software Version 5.2. User manual, Astronomical Institute, University of Bern, Bern Open Publishing. [doi:10.7892/boris.72297](https://doi.org/10.7892/boris.72297)
* Dach R, Schaer S, Arnold D, Brockmann E, Kalarus M, Kobel C, Lasser M, Stebler P, Jäggi A (2026) CODE final product series for the IGS. Astronomical Institute, University of Bern. [doi:10.48620/97773](https://doi.org/10.48620/97773)
* Davis JL, Herring TA, Shapiro II, Rogers AEE, Elgered G (1985) Geodesy by radio interferometry: Effects of atmospheric modeling errors on estimates of baseline length. Radio Science 20(6):1593-1607. [doi:10.1029/RS020i006p01593](https://doi.org/10.1029/RS020i006p01593)
* Dissanayake G, Sukkarieh S, Nebot E, Durrant-Whyte H (2001) The aiding of a low-cost strapdown inertial measurement unit using vehicle model constraints for land vehicle applications. IEEE Trans Robot Autom 17(5):731-747. [doi:10.1109/70.964672](https://doi.org/10.1109/70.964672)
* El-Sheimy N, Hou H, Niu X (2008) Analysis and Modeling of Inertial Sensors Using Allan Variance. IEEE Trans Instrum Meas 57(1):140-149. [doi:10.1109/TIM.2007.908635](https://doi.org/10.1109/TIM.2007.908635)
* Estey LH, Meertens CM (1999) TEQC: The multi-purpose toolkit for GPS/GLONASS data. GPS Solutions 3(1):42-49. [doi:10.1007/PL00012778](https://doi.org/10.1007/PL00012778)
* Euler HJ, Keenan CR, Zebhauser BE, Wübbena G (2001) Study of a simplified approach in utilizing information from permanent reference station arrays. Proc. ION GPS 2001, Salt Lake City, 379-391. <https://www.ion.org/publications/abstract.cfm?articleID=1727>
* European Union, European GNSS (Galileo) Open Service Signal-In-Space Interface Control Document (OS SIS ICD). <https://www.gsc-europa.eu/sites/default/files/sites/all/files/Galileo_OS_SIS_ICD_in_force.pdf>
* Farrell JA, Barth M (1999) The Global Positioning System and Inertial Navigation. McGraw-Hill, New York. ISBN 0-07-022045-X
* Fritsche M, Dietrich R, Knöfel C, Rülke A, Vey S, Rothacher M, Steigenberger P (2005) Impact of higher-order ionospheric terms on GPS estimates. Geophys Res Lett 32(23):L23311. [doi:10.1029/2005GL024342](https://doi.org/10.1029/2005GL024342)
* Ge M, Gendt G, Rothacher M, Shi C, Liu J (2008) Resolution of GPS carrier-phase ambiguities in Precise Point Positioning (PPP) with daily observations. J Geod 82:389-399. [doi:10.1007/s00190-007-0187-4](https://doi.org/10.1007/s00190-007-0187-4)
* Geng J, Bock Y (2013) Triple-frequency GPS precise point positioning with rapid ambiguity resolution. J Geod 87(5):449-460. [doi:10.1007/s00190-013-0619-2](https://doi.org/10.1007/s00190-013-0619-2)
* Geng J, Bock Y (2016) GLONASS fractional-cycle bias estimation across inhomogeneous receivers for PPP ambiguity resolution. J Geod 90:379-396. [doi:10.1007/s00190-015-0879-0](https://doi.org/10.1007/s00190-015-0879-0)
* Geng J, Wen Q, Zhang Q, Li G, Zhang K (2022b) GNSS observable-specific phase biases for all-frequency PPP ambiguity resolution. J Geod 96:11. [doi:10.1007/s00190-022-01602-3](https://doi.org/10.1007/s00190-022-01602-3)
* Geng J, Zhang Q, Li G, Liu J, Liu D (2022a) Observable-specific phase biases of Wuhan multi-GNSS experiment analysis center's rapid satellite products. Satellite Navigation 3:23. [doi:10.1186/s43020-022-00084-0](https://doi.org/10.1186/s43020-022-00084-0)
* Ghilani CD (2017) Adjustment Computations: Spatial Data Analysis, 6th edn. Wiley, chapter 17. [doi:10.1002/9781119390664](https://doi.org/10.1002/9781119390664)
* Gini F, Hauschild A (eds) (2024) RINEX: The Receiver Independent Exchange Format, Version 4.02. IGS/RTCM RINEX Committee. <https://files.igs.org/pub/data/format/rinex_4.02.pdf>
* Global Navigation Satellite System GLONASS, Interface Control Document, Navigational radiosignal in bands L1, L2, Edition 5.1. Russian Institute of Space Device Engineering, Moscow, 2008. <https://www.unavco.org/help/glossary/docs/ICD_GLONASS_5.1_(2008)_en.pdf>
* Groves PD (2013) Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems, 2nd edn. Artech House, Boston. ISBN 978-1-60807-005-3
* Guo F, Li X, Liu W (2016) Mitigating BeiDou satellite-induced code bias: taking into account the stochastic model of corrections. Sensors 16(6):909. [doi:10.3390/s16060909](https://doi.org/10.3390/s16060909)
* Gurtner W, Estey L (2007) RINEX: The Receiver Independent Exchange Format Version 2.11. IGS/RTCM RINEX Working Group. <https://files.igs.org/pub/data/format/rinex211.txt>
* Han S, Rizos C (1996) GPS network design and error mitigation for real-time continuous array monitoring systems. Proc. ION GPS-96, Kansas City, 1827-1836. <https://www.ion.org/publications/abstract.cfm?articleID=2720>
* Hatanaka Y (2008) A compression format and tools for GNSS observation data. Bulletin of the Geographical Survey Institute 55:21-30. <https://www.gsi.go.jp/common/000045517.pdf>
* Hernández-Pajares M, Juan JM, Sanz J, Orús R (2007) Second-order ionospheric term in GPS: Implementation and impact on geodetic estimates. J Geophys Res 112:B08417. [doi:10.1029/2006JB004707](https://doi.org/10.1029/2006JB004707)
* Hernández-Pajares M, Juan JM, Sanz J, Orus R, Garcia-Rigo A, Feltens J, Komjathy A, Schaer SC, Krankowski A (2009) The IGS VTEC maps: a reliable source of ionospheric information since 1998. J Geod 83(3-4):263-275. [doi:10.1007/s00190-008-0266-1](https://doi.org/10.1007/s00190-008-0266-1)
* Hersbach H, Bell B, Berrisford P, et al. (2020) The ERA5 global reanalysis. Q J R Meteorol Soc 146(730):1999-2049. [doi:10.1002/qj.3803](https://doi.org/10.1002/qj.3803)
* Hilla S (2016) The Extended Standard Product 3 Orbit Format (SP3-d). National Geodetic Survey, NOAA. <https://files.igs.org/pub/data/format/sp3d.pdf>
* Hosking JRM (1981) Fractional differencing. Biometrika 68(1):165-176. [doi:10.1093/biomet/68.1.165](https://doi.org/10.1093/biomet/68.1.165)
* IGS (1998) New IGS ERP Format (version 2). IGS Electronic Mail 1943. <https://files.igs.org/pub/data/format/erp.txt>
* International Association of Geomagnetism and Aeronomy (2024) IGRF-14. Zenodo. [doi:10.5281/zenodo.14012302](https://doi.org/10.5281/zenodo.14012302)
* International Association of Oil & Gas Producers (IOGP), EPSG Geodetic Parameter Dataset. <https://epsg.org>
* International Service for the Geoid, ISG format specifications. <https://www.isgeoid.polimi.it/Geoid/format_specs.html>
* IS-GPS-200, NAVSTAR GPS Space Segment/Navigation User Interfaces, Revision N, 2022. <https://www.gps.gov/sites/default/files/2025-07/IS-GPS-200N.pdf>
* IS-GPS-705, NAVSTAR GPS Space Segment/User Segment L5 Interfaces, Revision J, 2022. <https://www.gps.gov/sites/default/files/2025-07/IS-GPS-705J.pdf>
* ISRO, Indian Regional Navigation Satellite System Signal in Space ICD for Standard Positioning Service, Version 1.1, 2017. <https://www.isro.gov.in/media_isro/pdf/SateliteNavigation/irnss_sps_icd_version1.1-2017.pdf>
* Johnston G, Riddell A, Hausler G (2017) The International GNSS Service. In: Teunissen PJG, Montenbruck O (eds) Springer Handbook of Global Navigation Satellite Systems, 967-982. [doi:10.1007/978-3-319-42928-1_33](https://doi.org/10.1007/978-3-319-42928-1_33)
* Kalman RE (1960) A new approach to linear filtering and prediction problems. J Basic Eng 82(1):35-45. [doi:10.1115/1.3662552](https://doi.org/10.1115/1.3662552)
* Kaplan ED, Hegarty CJ (eds) (2017) Understanding GPS/GNSS: Principles and Applications, 3rd edn. Artech House, section 2.6 "Obtaining User Velocity"
* Karney CFF (2011) Transverse Mercator with an accuracy of a few nanometers. J Geodesy 85(8):475-485. [doi:10.1007/s00190-011-0445-3](https://doi.org/10.1007/s00190-011-0445-3)
* Karney CFF, GeographicLib: geoid grids and test data for projections and geoid heights. <https://geographiclib.sourceforge.io>
* Keys RG (1981) Cubic convolution interpolation for digital image processing. IEEE Trans Acoust Speech Signal Process 29(6):1153-1160. [doi:10.1109/TASSP.1981.1163711](https://doi.org/10.1109/TASSP.1981.1163711)
* Klobuchar JA (1987) Ionospheric time-delay algorithm for single-frequency GPS users. IEEE Trans Aerosp Electron Syst AES-23(3):325-331. [doi:10.1109/TAES.1987.310829](https://doi.org/10.1109/TAES.1987.310829)
* Koch KR (1999) Parameter Estimation and Hypothesis Testing in Linear Models, 2nd edn. Springer. [doi:10.1007/978-3-662-03976-2](https://doi.org/10.1007/978-3-662-03976-2)
* Kouba J (2008) Implementation and testing of the gridded Vienna Mapping Function 1 (VMF1). J Geod 82:193-205. [doi:10.1007/s00190-007-0170-0](https://doi.org/10.1007/s00190-007-0170-0)
* Kouba J (2015) A Guide to Using International GNSS Service (IGS) Products. Natural Resources Canada, Ottawa. <https://files.igs.org/pub/resource/pubs/UsingIGSProductsVer21_cor.pdf>
* Kouba J, Héroux P (2001) Precise point positioning using IGS orbit and clock products. GPS Solutions 5(2):12-28. [doi:10.1007/PL00012883](https://doi.org/10.1007/PL00012883)
* Krüger L (1912) Konforme Abbildung des Erdellipsoids in der Ebene. Veröffentlichung des Königlich Preuszischen Geodätischen Institutes, Neue Folge 52. Teubner, Leipzig. [doi:10.2312/GFZ.b103-krueger28](https://doi.org/10.2312/GFZ.b103-krueger28)
* Landau H, Vollath U, Chen X (2002) Virtual reference station systems. Journal of Global Positioning Systems 1(2):137-143. [doi:10.5081/jgps.1.2.137](https://doi.org/10.5081/jgps.1.2.137)
* Landskron D, Böhm J (2018a) VMF3/GPT3: refined discrete and empirical troposphere mapping functions. J Geod 92:349-360. [doi:10.1007/s00190-017-1066-2](https://doi.org/10.1007/s00190-017-1066-2)
* Landskron D, Böhm J (2018b) Refined discrete and empirical horizontal gradients in VLBI analysis. J Geod 92:1387-1399. [doi:10.1007/s00190-018-1127-1](https://doi.org/10.1007/s00190-018-1127-1)
* Laurichesse D, Mercier F, Berthias JP, Broca P, Cerri L (2009) Integer ambiguity resolution on undifferenced GPS phase measurements and its application to PPP and satellite precise orbit determination. Navigation 56(2):135-149. [doi:10.1002/j.2161-4296.2009.tb01750.x](https://doi.org/10.1002/j.2161-4296.2009.tb01750.x)
* Loyer S, Banville S, Geng J, Strasser S (2021) Exchanging satellite attitude quaternions for improved GNSS data processing consistency. Adv Space Res 68(6):2441-2452. [doi:10.1016/j.asr.2021.04.049](https://doi.org/10.1016/j.asr.2021.04.049)
* Lyard FH, Allain DJ, Cancet M, Carrère L, Picot N (2021) FES2014 global ocean tide atlas: design and performance. Ocean Science 17:615-649. [doi:10.5194/os-17-615-2021](https://doi.org/10.5194/os-17-615-2021)
* Marini JW (1972) Correction of satellite tracking data for an arbitrary tropospheric profile. Radio Science 7(2):223-231. [doi:10.1029/RS007i002p00223](https://doi.org/10.1029/RS007i002p00223)
* Marut G (2022) RINEX files from low-cost GNSS receivers in Wrocław, Poland; January - March, 2021. Zenodo [data set]. [doi:10.5281/zenodo.6488497](https://doi.org/10.5281/zenodo.6488497)
* Mathews PM, Dehant V, Gipson JM (1997) Tidal station displacements. J Geophys Res 102(B9):20469-20477. [doi:10.1029/97JB01515](https://doi.org/10.1029/97JB01515)
* Melbourne WG (1985) The case for ranging in GPS-based geodetic systems. Proc. First International Symposium on Precise Positioning with the Global Positioning System, Rockville, MD, 373-386
* Montenbruck O, Gill E (2000) Satellite Orbits: Models, Methods and Applications. Springer. [doi:10.1007/978-3-642-58351-3](https://doi.org/10.1007/978-3-642-58351-3)
* Montenbruck O, Hugentobler U, Dach R, Steigenberger P, Hauschild A (2012) Apparent clock variations of the Block IIF-1 (SVN62) GPS satellite. GPS Solutions 16(3):303-313. [doi:10.1007/s10291-011-0232-x](https://doi.org/10.1007/s10291-011-0232-x)
* Montenbruck O, Schmid R, Mercier F, Steigenberger P, Noll C, Fatkulin R, Kogure S, Ganeshan AS (2015) GNSS satellite geometry and attitude models. Adv Space Res 56(6):1015-1029. [doi:10.1016/j.asr.2015.06.019](https://doi.org/10.1016/j.asr.2015.06.019)
* Narula L, LaChapelle DM, Murrian MJ, Wooten JM, Humphreys TE, de Toldi E, Morvant G, Lacambre JB (2020) TEX-CUP: The University of Texas Challenge for Urban Positioning. In: IEEE/ION Position, Location and Navigation Symposium (PLANS), 277-284. [doi:10.1109/PLANS46316.2020.9109873](https://doi.org/10.1109/PLANS46316.2020.9109873)
* Niell AE (1996) Global mapping functions for the atmosphere delay at radio wavelengths. J Geophys Res 101(B2):3227-3246. [doi:10.1029/95JB03048](https://doi.org/10.1029/95JB03048)
* Odijk D, Teunissen PJG (2008) ADOP in closed form for a hierarchy of multi-frequency single-baseline GNSS models. J Geod 82:473-492. [doi:10.1007/s00190-007-0197-2](https://doi.org/10.1007/s00190-007-0197-2)
* Odijk D, Zhang B, Khodabandeh A, Odolinski R, Teunissen PJG (2016) On the estimability of parameters in undifferenced, uncombined GNSS network and PPP-RTK user models by means of S-system theory. J Geod 90(1):15-44. [doi:10.1007/s00190-015-0854-9](https://doi.org/10.1007/s00190-015-0854-9)
* Odolinski R, Teunissen PJG (2017) Low-cost, high-precision, single-frequency GPS-BDS RTK positioning. GPS Solutions 21(3):1315-1330. [doi:10.1007/s10291-017-0613-x](https://doi.org/10.1007/s10291-017-0613-x)
* OGC KML 2.3 (OGC 12-007r2, 2015). Open Geospatial Consortium. <https://docs.ogc.org/is/12-007r2/12-007r2.html>
* Petovello MG (2003) Real-Time Integration of a Tactical-Grade IMU and GPS for High-Accuracy Positioning and Navigation. PhD thesis, University of Calgary, UCGE Report 20173. [doi:10.11575/PRISM/23031](https://doi.org/10.11575/PRISM/23031)
* Savage PG (1998a) Strapdown Inertial Navigation Integration Algorithm Design Part 1: Attitude Algorithms. J Guid Control Dyn 21(1):19-28. [doi:10.2514/2.4228](https://doi.org/10.2514/2.4228)
* Savage PG (1998b) Strapdown Inertial Navigation Integration Algorithm Design Part 2: Velocity and Position Algorithms. J Guid Control Dyn 21(2):208-221. [doi:10.2514/2.4242](https://doi.org/10.2514/2.4242)
* Øvstedal O (2002) Absolute positioning with single-frequency GPS receivers. GPS Solutions 5(4):33-44. [doi:10.1007/PL00012910](https://doi.org/10.1007/PL00012910)
* Pacione R, Douša J (2020) SINEX_TRO - Solution (Software/Technique) INdependent EXchange Format for TROpospheric and meteorological parameters, Version 2.00. <https://files.igs.org/pub/data/format/sinex_tro_v2.00.pdf>
* Pavlis NK, Holmes SA, Kenyon SC, Factor JK (2012) The development and evaluation of the Earth Gravitational Model 2008 (EGM2008). J Geophys Res Solid Earth 117(B4):B04406. [doi:10.1029/2011JB008916](https://doi.org/10.1029/2011JB008916)
* Petit G, Luzum B (eds) (2010) IERS Conventions (2010). IERS Technical Note 36, Verlag des Bundesamts für Kartographie und Geodäsie, Frankfurt am Main. <https://www.iers.org/iers/en/publications/technicalnotes/tn36>
* Pi X, Mannucci AJ, Lindqwister UJ, Ho CM (1997) Monitoring of global ionospheric irregularities using the Worldwide GPS Network. Geophys Res Lett 24(18):2283-2286. [doi:10.1029/97GL02273](https://doi.org/10.1029/97GL02273)
* Pope AJ (1976) The statistics of residuals and the detection of outliers. NOAA Technical Report NOS 65 NGS 1, National Geodetic Survey, Rockville, MD. <https://geodesy.noaa.gov/library/pdfs/NOAA_TR_NOS_0065_NGS_0001.pdf>
* Rauch HE, Tung F, Striebel CT (1965) Maximum likelihood estimates of linear dynamic systems. AIAA Journal 3(8):1445-1450. [doi:10.2514/3.3166](https://doi.org/10.2514/3.3166)
* Ray J, Gurtner W, Coleman MJ (2017) RINEX Extensions to Handle Clock Information, Version 3.04. <https://files.igs.org/pub/data/format/rinex_clock304.txt>
* re3data.org: VMF Data Server; editing status 2020-12-14; re3data.org - Registry of Research Data Repositories. [doi:10.17616/R3RD2H](https://doi.org/10.17616/R3RD2H)
* Romero I (ed) (2020) RINEX: The Receiver Independent Exchange Format, Version 3.05. IGS/RTCM RINEX WG. <https://files.igs.org/pub/data/format/rinex305.pdf>
* Rothacher M, Schmid R (2010) ANTEX: The Antenna Exchange Format, Version 1.4. <https://files.igs.org/pub/data/format/antex14.txt>
* Rothacher M, Thaller D (2006) SINEX - Solution (Software/technique) INdependent EXchange Format, Version 2.02. IERS. <https://www.iers.org/SharedDocs/Publikationen/EN/IERS/Documents/ac/sinex/sinex_v202_pdf.pdf>
* Rüeger JM (2002) Refractive index formulae for radio waves. Proc. FIG XXII International Congress, Washington, D.C., April 19-26, 2002, session JS28. <https://www.fig.net/resources/proceedings/fig_proceedings/fig_2002/Js28/JS28_rueger.pdf>
* Saastamoinen J (1972) Atmospheric correction for the troposphere and stratosphere in radio ranging satellites. In: Henriksen SW, Mancini A, Chovitz BH (eds) The Use of Artificial Satellites for Geodesy, Geophysical Monograph Series 15, American Geophysical Union, Washington, D.C., 247-251. [doi:10.1029/GM015p0247](https://doi.org/10.1029/GM015p0247)
* Schaer S (1999) Mapping and predicting the Earth's ionosphere using the Global Positioning System. Geodätisch-geophysikalische Arbeiten in der Schweiz 59, Schweizerische Geodätische Kommission, Zürich
* Schaer S (2018) SINEX_BIAS - Solution (Software/technique) INdependent EXchange Format for GNSS Biases, Version 1.00. swisstopo/AIUB. <https://files.igs.org/pub/data/format/sinex_bias_100.pdf>
* Schaer S, Gurtner W, Feltens J (1998) IONEX: The IONosphere Map EXchange Format Version 1. Proc. IGS Analysis Center Workshop, ESA/ESOC, Darmstadt, February 9-11, 1998, 233-247
* Schaer S, Villiger A, Arnold D, Dach R, Prange L, Jäggi A (2021) The CODE ambiguity-fixed clock and phase bias analysis products: generation, properties, and performance. J Geod 95:81. [doi:10.1007/s00190-021-01521-9](https://doi.org/10.1007/s00190-021-01521-9)
* Schaffrin B, Bock Y (1988) A unified scheme for processing GPS dual-band phase observations. Bulletin Géodésique 62(2):142-160. [doi:10.1007/BF02519222](https://doi.org/10.1007/BF02519222)
* Schenewerk M (2003) A brief review of basic GPS orbit interpolation strategies. GPS Solutions 6(4):265-267. [doi:10.1007/s10291-002-0036-0](https://doi.org/10.1007/s10291-002-0036-0)
* Scherneck HG (1991) A parametrized solid earth tide model and ocean tide loading effects for global geodetic baseline measurements. Geophys J Int 106(3):677-694. [doi:10.1111/j.1365-246X.1991.tb06339.x](https://doi.org/10.1111/j.1365-246X.1991.tb06339.x)
* Schön S, Brunner FK (2008) A proposal for modelling physical correlations of GPS phase observations. J Geod 82(10):601-612. [doi:10.1007/s00190-008-0211-3](https://doi.org/10.1007/s00190-008-0211-3)
* Schönemann E, Becker M, Springer T (2011) A new approach for GNSS analysis in a multi-GNSS and multi-signal environment. J Geod Sci 1(3):204-214. [doi:10.2478/v10156-010-0023-2](https://doi.org/10.2478/v10156-010-0023-2)
* Shi C, Gu S, Lou Y, Ge M (2012) An improved approach to model ionospheric delays for single-frequency Precise Point Positioning. Adv Space Res 49(12):1698-1708. [doi:10.1016/j.asr.2012.03.016](https://doi.org/10.1016/j.asr.2012.03.016)
* Singer RA (1970) Estimating optimal tracking filter performance for manned maneuvering targets. IEEE Trans Aerosp Electron Syst AES-6(4):473-483. [doi:10.1109/TAES.1970.310128](https://doi.org/10.1109/TAES.1970.310128)
* Sleewaegen JM, Simsky A, de Wilde W, Boon F, Willems T (2012) Demystifying GLONASS inter-frequency carrier phase biases. Inside GNSS 7(3):57-61. <https://www.insidegnss.com/auto/mayjune12-Sleewaegen.pdf>
* Teunissen PJG (1995) The least-squares ambiguity decorrelation adjustment: a method for fast GPS integer ambiguity estimation. J Geod 70(1-2):65-82. [doi:10.1007/BF00863419](https://doi.org/10.1007/BF00863419)
* Teunissen PJG (1998) Success probability of integer GPS ambiguity rounding and bootstrapping. J Geod 72(10):606-612. [doi:10.1007/s001900050199](https://doi.org/10.1007/s001900050199)
* Teunissen PJG (1999) An optimality property of the integer least-squares estimator. J Geod 73(11):587-593. [doi:10.1007/s001900050269](https://doi.org/10.1007/s001900050269)
* Teunissen PJG (2006) The LAMBDA method for the GNSS compass. Artificial Satellites 41(3):89-103. [doi:10.2478/v10018-007-0009-1](https://doi.org/10.2478/v10018-007-0009-1)
* Teunissen PJG (2010) Integer least-squares theory for the GNSS compass. J Geod 84:433-447. [doi:10.1007/s00190-010-0380-8](https://doi.org/10.1007/s00190-010-0380-8)
* Thayer GD (1974) An improved equation for the radio refractive index of air. Radio Science 9(10):803-807. [doi:10.1029/RS009i010p00803](https://doi.org/10.1029/RS009i010p00803)
* TopoGrafix, GPX 1.1 Schema Documentation. <https://www.topografix.com/GPX/1/1/>
* Verhagen S, Teunissen PJG (2013) The ratio test for future GNSS ambiguity resolution. GPS Solutions 17(4):535-548. [doi:10.1007/s10291-012-0299-z](https://doi.org/10.1007/s10291-012-0299-z)
* Wahba G (1965) A Least Squares Estimate of Satellite Attitude (Problem 65-1). SIAM Rev 7(3):409. [doi:10.1137/1007077](https://doi.org/10.1137/1007077)
* Wallace DL (1959) Bounds on normal approximations to Student's and the chi-square distributions. Ann Math Statist 30(4):1121-1130. [doi:10.1214/aoms/1177706095](https://doi.org/10.1214/aoms/1177706095)
* Wanninger L (2012) Carrier-phase inter-frequency biases of GLONASS receivers. J Geod 86(2):139-148. [doi:10.1007/s00190-011-0502-y](https://doi.org/10.1007/s00190-011-0502-y)
* Wanninger L, Beer S (2015) BeiDou satellite-induced code pseudorange variations: diagnosis and therapy. GPS Solutions 19(4):639-648. [doi:10.1007/s10291-014-0423-3](https://doi.org/10.1007/s10291-014-0423-3)
* Wieser A (2007) GPS based velocity estimation and its application to an odometer. Engineering Geodesy - TU Graz, Shaker, Aachen
* Williams SDP (2003) The effect of coloured noise on the uncertainties of rates estimated from geodetic time series. J Geod 76(9-10):483-494. [doi:10.1007/s00190-002-0283-4](https://doi.org/10.1007/s00190-002-0283-4)
* Wilson EB, Hilferty MM (1931) The distribution of chi-square. Proc Natl Acad Sci USA 17(12):684-688. [doi:10.1073/pnas.17.12.684](https://doi.org/10.1073/pnas.17.12.684)
* Wu JT, Wu SC, Hajj GA, Bertiger WI, Lichten SM (1993) Effects of antenna orientation on GPS carrier phase. Manuscripta Geodaetica 18(2):91-98. [doi:10.1007/BF03655303](https://doi.org/10.1007/BF03655303)
* Wu Y, Pan X (2013) Velocity/Position Integration Formula Part I: Application to In-Flight Coarse Alignment. IEEE Trans Aerosp Electron Syst 49(2):1006-1023. [doi:10.1109/TAES.2013.6494395](https://doi.org/10.1109/TAES.2013.6494395)
* Wübbena G (1985) Software developments for geodetic positioning with GPS using TI-4100 code and carrier measurements. Proc. First International Symposium on Precise Positioning with the Global Positioning System, Rockville, MD, 403-412
* Wübbena G, Bagge A, Schmitz M (2001) Network-based techniques for RTK applications. GPS JIN 2001, Japan Institute of Navigation, Tokyo. <https://www.geopp.de/pdf/gpsjin01_p.pdf>
* Yoder JE, Humphreys TE (2023) Low-Cost Inertial Aiding for Deep-Urban Tightly Coupled Multi-Antenna Precise GNSS. NAVIGATION 70(1):navi.561. [doi:10.33012/navi.561](https://doi.org/10.33012/navi.561)
* Yunck TP (1993) Coping with the atmosphere and ionosphere in precise satellite and ground positioning. In: Vallance Jones A (ed) Environmental Effects on Spacecraft Positioning and Trajectories, Geophysical Monograph Series 73, American Geophysical Union, 1-16. [doi:10.1029/GM073p0001](https://doi.org/10.1029/GM073p0001)
* Yunck TP (1996) Orbit determination. In: Parkinson BW, Spilker JJ (eds) Global Positioning System: Theory and Applications, vol II, AIAA, 559-592. [doi:10.2514/5.9781600866395.0559.0592](https://doi.org/10.2514/5.9781600866395.0559.0592)
* Zhang J, Bock Y, Johnson H, Fang P, Williams S, Genrich J, Wdowinski S, Behr J (1997) Southern California Permanent GPS Geodetic Array: Error analysis of daily position estimates and site velocities. J Geophys Res 102(B8):18035-18055. [doi:10.1029/97JB01380](https://doi.org/10.1029/97JB01380)
* Zumberge JF, Heflin MB, Jefferson DC, Watkins MM, Webb FH (1997) Precise point positioning for the efficient and robust analysis of GPS data from large networks. J Geophys Res 102(B3):5005-5017. [doi:10.1029/96JB03860](https://doi.org/10.1029/96JB03860)
