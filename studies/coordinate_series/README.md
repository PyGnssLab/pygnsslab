# Validation of coordinate time series

Scripts behind the numbers in [docs/timeseries.md](../../docs/timeseries.md). All use one
day per month (the 15th) from December 2022 to November 2026.

| file | tests | with |
|---|---|---|
| `validate_series.py` | the whole chain: positions of `pygnsslab series` | velocities of IGS20, daily coordinates of CODE |
| `north_tec.py` | cause of the difference in north at low latitudes: the second-order effect of the ionosphere | ionosphere maps of CODE |
| `validate_model.py` | the motion model alone, 193 stations | coordinates of CODE, velocities of IGS20 |
| `simulate.py` | uncertainties, number of days, steps | simulated series with known motion |
| `results/` | their output; `results/positions`: the 612 daily positions; `*_second_order*`: the same for 12 stations with the option `--second-order` (570 positions) | |

```
pygnsslab series MATE POTS REYK HOFN KOUR SUTM COCO KIRU NKLG HOB2 MERS PTVL WSRT \
    --start 2022-12-15 --end 2026-11-15 --every month --dir results/positions --jobs 4
python validate_series.py results/positions --steps PTVL:2024-12-17
python north_tec.py results/positions
python validate_model.py 2022-12-15 2026-11-15
python simulate.py --jobs 4
```

The first command takes about 50 minutes on four processors. With the positions in
`results/positions` it has nothing left to do except for the ten days without an
observation file; choose another directory to repeat the processing.

The coordinates of CODE are not independent of ours, as both use the same satellite orbits
and clocks. The velocities of IGS20 are, but they are from data before 2021.
