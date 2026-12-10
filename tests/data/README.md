# Test data

Small excerpts of real, publicly available GNSS files used by the test-suite.

| file | source |
|------|--------|
| `ZIMM00CHE_R_20241000000_03H_30S_MO.*`, `ankr1000_20min.10*`, `ankr1000.10m.Z` | IGS station data, BKG GNSS Data Center (first hours / minutes of the daily files; the `.rnx.gz` / `.10o.gz` files were produced with the reference `CRX2RNX` tool and serve as the expected result of the Hatanaka decompression) |
| `brdc1000.24n.gz`, `BRDC00IGS_*`, `BRD400DLR_*` | IGS / DLR merged broadcast ephemerides (records of 2 hours, SBAS removed) |
| `IGS0OPSFIN_*` | IGS final combined orbit, clock (satellite records only) and ERP products |
| `COD0OPSFIN_*`, `COD0MGXFIN_*` | CODE analysis centre products (AIUB), excerpts |
| `CAS0OPSRAP_*_DCB_sat.BIA.gz` | CAS differential code biases, satellite records |
| `igs20_sample.atx.gz` | `igs20.atx` reduced to the GPS satellites of 2024-04-09 and three receiver antennas |
| `IGS20_sample.ssc.gz` | IGS20 reference frame, four stations |

The files are redistributed for testing only; please obtain complete and
current data from the archives (see `pygnsslab.download`).
