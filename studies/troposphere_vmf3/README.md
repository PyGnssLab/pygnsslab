# Troposphere models: validation of VMF3, GRAD and GPT3

Scripts and result tables behind section 8 of
[docs/troposphere.md](../../docs/troposphere.md). All data are downloaded
by the scripts (TU Wien VMF Data Server, CODE final products and
troposphere files, BKG/IGS observation files); `results/` holds the small
CSV tables, the large intermediate pickles are not kept.

| script | what it does | run time |
|---|---|---|
| `a_ztd.py DAY ...` | a priori zenith total delay of the five models at every station of the CODE final troposphere file (`COD0OPSFIN_*_TRO`) that is in the TU Wien station list, every hour, minus the CODE estimate; also the GRAD/GPT3 gradients against the CODE gradients | ~10 s per day after the downloads |
| `b_static_ppp.py DAY ST1,ST2,...` | daily static PPP (GPS+Galileo, CODE final, float, 5 min sampling) with each model and 3°/7° elevation masks, position minus the CODE/IGS/EPN reference coordinates, hourly ZTD minus CODE | ~2 s per solution |
| `c_kinematic_ppp.py DAY ST1,... MASK` | daily kinematic PPP (30 s, forward only, epoch-wise positions), also VMF3 without the a priori gradients | ~10 s per solution |
| `export_csv.py` | the pickles of the three scripts as CSV tables in `results/` | |
| `summary.py` | the tables of the documentation from the CSV files | |
| `figure.py OUT.png` | the figure of the documentation from the CSV files | |

Days used: 2025-11-24 to 2025-11-30 and 2025-07-14 to 2025-07-20.
Stations of the PPP runs: WTZR, JOZE, GRAZ, ZIMM, UNB3, URUM, ALIC, NKLG,
MKEA, CHPI, TSK2, SUTM (TSK2 has reference coordinates on five of the days
only). Kinematic runs: 2025-11-27 (7° and 3° masks) and 2025-07-16 (7°).

```
python studies/troposphere_vmf3/a_ztd.py 2025-11-24 2025-11-25 2025-11-26 2025-11-27 2025-11-28 2025-11-29 2025-11-30
python studies/troposphere_vmf3/b_static_ppp.py 2025-11-27 WTZR,JOZE,GRAZ,ZIMM,UNB3,URUM,ALIC,NKLG,MKEA,CHPI,TSK2,SUTM
python studies/troposphere_vmf3/c_kinematic_ppp.py 2025-11-27 WTZR,JOZE,GRAZ,ZIMM,UNB3,URUM,ALIC,NKLG,MKEA,CHPI,TSK2,SUTM 7
python studies/troposphere_vmf3/export_csv.py
python studies/troposphere_vmf3/summary.py
python studies/troposphere_vmf3/figure.py docs/images/troposphere_validation.png
```

The car drive of `examples/kinematic_zenodo.py` was run with
`--troposphere gpt2w`, `vmf3` and `gpt3` (see the documentation).

CSV columns: `a_ztd_station_days.csv` has per station and day the number of
hourly epochs and the RMS and mean of (model − CODE) in mm for each model;
`b_static_sessions.csv` the east/north/up difference to the reference in mm
and the RMS of the hourly ZTD differences to CODE per station, day, mask
and model; `c_kinematic_sessions.csv` the RMS of the epoch-wise east, north
and up differences after the first hour.
