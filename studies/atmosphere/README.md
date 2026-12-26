# Validation of water vapour and TEC

Scripts behind the accuracies in [docs/atmosphere.md](../../docs/atmosphere.md).

| file | |
|---|---|
| `validate_pwv.py` | zenith delays against CODE, water vapour and pressure against ERA5, at 20 stations with a barometer |
| `validate_tec.py` | receiver biases and vertical TEC against CODE at 12 stations |
| `results/` | their output for 2026-10-13 and 2026-11-20 |

```
pip install numcodecs                                   # only to read ERA5
python validate_pwv.py 2026-10-13 2026-11-20 --jobs 4
python validate_tec.py 2026-10-13 2026-11-20 --jobs 4   # Wuhan products, Earthdata login
```

ERA5 is read from the public copy on Google Cloud (ARCO ERA5; Copernicus Climate
Change Service, Hersbach et al. 2020), about 70 MB per day in the cache. Its water vapour is moved to the
height of the station with a scale height of 2 km, which is not reliable where the model
surface is hundreds of metres off (Salta, Bishkek, Sutherland).

Two findings:

* **VMF3 pressure.** The pressure that follows from the hydrostatic delays of VMF3 with
  Saastamoinen's formula was 1.00110 times the ERA5 pressure (median of 20 stations),
  exactly the ratio of the refractivity constants 77.689 and 77.604 K/hPa.
  `water_vapour` corrects for it.
* **GPS receiver biases.** They seemed to fall into two groups, 1.2 ns apart: receivers
  that measure C1C and C1W differently (Septentrio PolaRx5) and the others. With the
  difference taken from the observations the scatter is the same for all.
