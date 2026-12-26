# Validation of coordinate time series

Scripts behind the numbers in [docs/timeseries.md](../../docs/timeseries.md). All use one
day per month (the 15th) from December 2022 to November 2026.

| file | tests | with |
|---|---|---|
| `validate_series.py` | the whole chain: positions of `pygnsslab series` | velocities of IGS20, daily coordinates of CODE |
| `validate_model.py` | the motion model alone, 193 stations | coordinates of CODE, velocities of IGS20 |
| `simulate.py` | uncertainties, number of days, steps | simulated series with known motion |
| `results/` | output of `validate_model.py` and `simulate.py`; that of `validate_series.py` follows | |

```
pygnsslab series MATE POTS REYK HOFN KOUR SUTM COCO KIRU NKLG HOB2 MERS PTVL WSRT \
    --start 2022-12-15 --end 2026-11-15 --every month --dir results/positions --jobs 4
python validate_series.py results/positions
python validate_model.py 2022-12-15 2026-11-15
python simulate.py --jobs 4
```

The first command takes about 45 minutes on four processors and 5 GB of downloads.
