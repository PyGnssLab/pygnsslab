# Two antennas that move: vector, heading and pitch

How accurate are the vector between two moving antennas and its direction (`RelativeConfig(moving_base=True)`, `pygnsslab relative --moving-base`)?

No public data set was found that contains the raw observations of two antennas on one moving platform. So the test has three parts, and none of them is
a real vehicle with two antennas:

* `stations.py`: neighbouring permanent stations of known positions, processed as if both moved. Real antennas, reflections and receivers, no motion.
* `drive.py`: real observations of such stations, moved by calculation onto two antennas of a vehicle that drives and turns. Known motion, real noise.
* `car.py`: a car as base and a station at rest as rover. Real motion, but no heading.

## Car

The vector from the car to the station JOZE, computed without any knowledge of the position of the car, against the ordinary baseline of the same
data (Zenodo [19347614](https://doi.org/10.5281/zenodo.19347614), CC BY 4.0, 50 minutes, 1 Hz, 72 m to 13.8 km, up to 16.7 m/s). The same 1019 epochs are fixed.

| difference of the vectors [mm] | median | 95 % | largest |
|---|---:|---:|---:|
| way of the car between the two measurements (0.84 ms) taken into account | 0.04 | 0.20 | 8.5 |
| not taken into account | 7.14 | 11.89 | 14.5 |
