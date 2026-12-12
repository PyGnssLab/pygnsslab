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
| `JOZE00POL_R_20253312000_02H_30S_CO.rnx.gz` | EPN/IGS station JOZE, 2025-11-27 20:00-22:00, BeiDou B1I/B3I only (`C2I L2I C6I L6I S2I S6I`), written with `pygnsslab.io.write_rinex_obs` from the daily file of the BKG GNSS Data Center; used by `test_beidou.py` |
| `WUM0MGXRAP_20253310000_*_C_sample.*` | Wuhan University rapid MGEX products of 2025-11-27 (CDDIS), BeiDou satellites only: orbit 19:00-23:00, 30 s clocks 19:30-22:30, observable-specific biases. Their BeiDou-2 clocks have the ~15 m code-datum offset described in `docs/beidou.md` |
| `WTZS00DEU_R_20262850600_01H_30S_MO.rnx.gz`, `WTZ200DEU_R_20262850600_01H_30S_MO.rnx.gz` | EPN stations WTZS (Septentrio PolaRx5TR) and WTZ2 (Leica GR50) at Wettzell, connected to the same antenna (zero baseline), 2026-10-12 06:00-07:00: GPS `C1C L1C C2W L2W` and GLONASS `C1C L1C C1P L1P C2P L2P C2C L2C`, written with `pygnsslab.io.write_rinex_obs` from the daily files of the BKG GNSS Data Center. The receivers differ by about 2.5 cm per channel number in their GLONASS inter-frequency phase biases; the WTZS header lists only 11 GLONASS channels. Used by `test_glonass.py` |
| `BRDC00IGS_R_20262850400_04H_GR.rnx.gz` | IGS merged broadcast ephemerides of 2026-10-12, GPS and GLONASS records of 04:00-07:59 |
| `V3GR_20240409.H00_sample.gz`, `V3GR_20240409.H06_sample.gz` | VMF3 + GRAD grid files (1°x1°, operational) of the VMF Data Server of TU Wien (vmf.geo.tuwien.ac.at, based on ECMWF data, CC BY 4.0), regional extract 40.5-54.5 N, 0.5-19.5 E; used by `test_vmf3.py` |
| `orography_ell_1x1_sample.txt.gz` | ellipsoidal heights of the same grid points (TU Wien `orography_ell_1x1`), as `lat lon h_ell` |
| `2024100.v3gr_g_sample.gz`, `gnss_ell_sample.gz` | site-wise VMF3 + GRAD values of ZIMM and WTZR for 2024-04-09 and the coordinates of ZIMM, WTZR and JOZE from `gnss.ell` (TU Wien) |
| `igs20_2388_beidou_sample.atx.gz` | BeiDou satellite antennas of `igs20_2388.atx` valid on 2025-11-27, and the `SEPCHOKE_B3E6 NONE` receiver antenna of `igs20.atx` |

The files are redistributed for testing only; please obtain complete and
current data from the archives (see `pygnsslab.download`).
