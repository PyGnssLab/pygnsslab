# Test data

Small excerpts of real, publicly available GNSS files used by the test-suite.

| file | source |
|------|--------|
| `ZIMM00CHE_R_20241000000_03H_30S_MO.*`, `ankr1000_20min.10*`, `ankr1000.10m.Z` | IGS station data, BKG GNSS Data Center (first hours / minutes of the daily files; the `.rnx.gz` / `.10o.gz` files were produced with the reference `CRX2RNX` tool and serve as the expected result of the Hatanaka decompression) |
| `ZIM200CHE_R_20241000000_03H_30S_GO.rnx.gz` | second receiver at Zimmerwald, 18.8 m from ZIMM (EUREF station data from the BKG GNSS Data Center): GPS L1/L2 observations of the first three hours, written with `pygnsslab.io.write_rinex_obs`; used for the baseline tests |
| `brdc1000.24n.gz`, `BRDC00IGS_*`, `BRD400DLR_*` | IGS / DLR merged broadcast ephemerides (records of 2 hours, SBAS removed) |
| `IGS0OPSFIN_*` | IGS final combined orbit, clock (satellite records only) and ERP products |
| `COD0OPSFIN_*`, `COD0MGXFIN_*` | CODE analysis centre products (AIUB), excerpts. The files used by the ambiguity-resolution tests cover the GPS satellites for the first three hours of the day: orbit (with the day boundary epoch twice, as in the files of two consecutive days), 30 s clocks, code and phase biases (`OSB_GPS_sample`), attitude quaternions every 5 minutes (`ATT_sample`) and the daily ERP file |
| `CAS0OPSRAP_*_DCB_sat.BIA.gz` | CAS differential code biases, satellite records |
| `igs20_sample.atx.gz` | `igs20.atx` reduced to the GPS satellites of 2024-04-09 and four receiver antennas |
| `igs20_2309_satellites_sample.atx.gz` | GPS satellite antennas of `igs20_2309.atx`, the ANTEX version in use in April 2024 (IGS archive) |
| `IGS20_sample.ssc.gz` | IGS20 reference frame, four stations |

The files are redistributed for testing only; please obtain complete and
current data from the archives (see `pygnsslab.download`).
