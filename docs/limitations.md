# Limitations

* Ambiguity resolution needs satellite phase biases that are consistent
  with the clocks (tested with the CODE final products, operational and
  MGEX, and the Wuhan all-frequency rapid products) and works for GPS,
  Galileo and, with the Wuhan products, BeiDou-3. GLONASS needs satellite
  phase biases that no analysis centre publishes; pygnsslab can estimate
  them from a network (`pygnsslab glonass-biases`), but GLONASS integers
  did not improve PPP over float GLONASS in our validation, and Trimble and
  Topcon receivers rarely fix
  ([details](glonass.md#10-ppp-glonass-ambiguities-with-network-satellite-biases)).
  The ionosphere-free engine uses two frequencies per constellation;
  three frequencies need the uncombined engine. Ambiguity resolution
  improves the horizontal components, in particular of short sessions; the
  height of a 24 h solution is not improved (see [Accuracy](accuracy.md)).
* Uncombined PPP (`ppp_uc`) has no smoother, and in static mode its final position is the float
  state of the last epoch unless `fix_final` is set (the epoch-wise series is fixed). With `fix_final` the positions of 23 stations on one day were on average 2 mm too far west
  ([study](../studies/static_sigma/README.md)); the cause is not known. In kinematic mode it converges
  more slowly than the ionosphere-free engine in our tests; the global
  ionosphere map is too coarse to help. GLONASS is not processed. Code
  biases of all frequencies used are needed, so a third frequency without
  biases in the products stays float.
* PPP with one frequency is limited by errors of the code that do not average out: some centimetres
  even after a day ([study](../studies/single_frequency/README.md)). Its ambiguities are not resolved.
* Transformations between reference frames need a velocity for another epoch; the plate motion model is
  not valid near plate boundaries.
* Map coordinates are Transverse Mercator only (UTM, 3-degree zones); Lambert and other projections can be
  [connected](extending.md#coordinates-and-heights), for example from PROJ. Heights are ellipsoidal unless a geoid model is given, and the height above the geoid is only as
  good as the model: EGM2008 is good to a decimetre at best and does not know the zero of national height systems.
* Network RTK interpolates the corrections for one rover position per run
  and does not extrapolate (the rover must be inside the network);
  dual-frequency GPS, Galileo (BeiDou with `--bands`), no GLONASS;
  corrections exist at the master's epochs only. It has been tested with
  one network of EPN stations 23-136 km apart, where it is unreliable when
  the ionosphere is active (around midday); the network processing is a
  post-processing of daily files, not a real-time service, and the
  corrections are not written as RTCM messages.
* The formal standard deviations of static PPP positions are too small, because the filter treats the errors of the epochs as independent: over 24 hours the errors are three to
  nine times as large. `realistic_sigma()` gives values that fit ([study](../studies/static_sigma/README.md)), but only for the engine `ppp` with two frequencies, final or rapid products and a good antenna at rest. For the
  uncombined engine and for static baselines there is only the formal value.
* With a base station only the epochs that both receivers have are used by default. `base_epochs="last"` or `"interpolate"` uses the others as well, together with
  `error_correlation_time` ([study](../studies/high_rate/README.md)).
* In a city few ambiguities are resolved if the base station is several kilometres away. Options for the atmosphere, the motion of the car and held integers raise
  the fixed share in Tokyo from 56 to 73 %, but two of three drives through Nagoya remain poor, and RTKLIB-EX is still clearly better there ([study](../studies/city_integers/README.md)).
* In static mode the epoch-wise fixed series uses the current arcs only; the
  final position uses all arcs of the session.
* The smoother keeps the filter states of all epochs in memory (about 20 MB
  for a day of 30 s GPS data, more with four constellations); it is skipped
  above a configurable limit, e.g. for a full day of 1 Hz data.
* Troposphere: VMF3 needs the operational files of TU Wien, which appear
  about one day after the observations (GPT3 is used meanwhile); VMF1
  grids and ray-traced slant delays are not used. VMF3 is the default since
  0.4.0 (GPT2w + VMF1 before; `--troposphere gpt2w` reproduces it).
* The standard deviations of positions from the code with one frequency are
  too optimistic: the broadcast model leaves half of the ionospheric delay,
  an error that all satellites share.
* In baselines GLONASS is fixed only together with another constellation.
* In baselines, the ROTI and the quality check a slip of one cycle can stay unseen if the
  ionosphere changes by decimetres from epoch to epoch; PPP has a detector without this
  problem ([study](../studies/cycle_slips/README.md#geomagnetic-storms)).
* Ocean loading uses the 11 main constituents without nodal corrections, and
  only stations in the BLQ file of CODE can be looked up automatically.
* Of the higher-order effects of the ionosphere only the second order is
  corrected, on request (`--second-order`); the third order and the bending of
  the rays are not modelled.
* Without an attitude file the nominal yaw attitude is used (no eclipse /
  noon-turn models); GLONASS code observations are down-weighted instead of
  estimating inter-frequency biases.
* Relative positioning uses the original frequencies of a dual-frequency
  pair; it is validated up to 103 km (static, four hours). There is no ionosphere-free
  long-baseline mode. Heading and pitch from two antennas were tested with stations at rest, with a simulated drive (real observations) and with a car against a
  station at rest, not with two antennas on a real vehicle ([study](../studies/moving_base/README.md)); roll needs a third antenna and is not computed. With one frequency baselines beyond some 15 km are not reliable, near the
  equator already at some kilometres ([study](../studies/single_frequency_baselines/README.md)). The adjustment of a network combines
  finished baselines; correlations between baselines of the same session are not taken into
  account. GLONASS double
  differences are fixed (validated on baselines up to 59 m, static
  receivers processed kinematically); network RTK leaves GLONASS out.
  Baselines of more than a few kilometres in
  a city, with frequent signal blockages, are fixed only now and then.
* Without an IMU moving receivers were developed with one public data set (the car drive in
  [Accuracy](accuracy.md)) that has no independent reference trajectory, only an RTKLIB
  solution of the same data; seven others with a reference were used for the tests with an IMU. In the car data the cycle slip detector
  starts many more Galileo arcs than the receiver's loss-of-lock flags and
  the data gaps explain; whether these are real slips is open.
* With an IMU: where the ambiguities are not fixed, the stated standard deviations of position and velocity are several times too small in a city; 4 % of the fixed epochs of the drives in Japan were more than
  20 cm wrong. The uncombined engine and network RTK cannot use an IMU. Wheel sensors, cameras and several antennas are not supported, and the scale factors of the sensors are not estimated.
  Base stations 7 to 10 km away gave few fixed epochs in a city with the default settings ([study](../studies/gnss_ins/README.md)).
* PPP ambiguity resolution needs long arcs (10 minutes by default); in the
  city drive, with 2-minute arcs, it fixed 43 % of the epochs with the Wuhan
  products (GPS+Galileo+BeiDou-3) and none with those of CODE.
* Lenient signal matching assumes, as the analysis centres' conventions
  do, that all tracking modes of a band share the phase bias and that the
  data, pilot and combined channels of a signal share the code bias; a
  product that breaks this would make the substituted satellites fix wrongly
  or not at all (`osb_matching="strict"` to check). A code observation
  of a signal the product has no OSB for (e.g. GPS `C1C` with `C1W` biases
  only) is never corrected with another signal's bias. ORBEX files with
  inertial (ECI) quaternions are not supported.
* NOAA/UNAVCO/other regional archives are not included.
