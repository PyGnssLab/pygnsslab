# Command line

`pygnsslab COMMAND --help` prints the options of a command; the pages below show the same.

```{include} commands.txt
```

## Examples

```bash
pygnsslab download obs 2024-04-09 --station WTZR ZIMM
pygnsslab download products 2024-04-09 --ac COD --systems GE
pygnsslab info WTZR00DEU_R_20241000000_01D_30S_MO.crx.gz
pygnsslab qc WTZR00DEU_R_20241000000_01D_30S_MO.crx.gz --satellites
pygnsslab crx2rnx file.crx.gz
pygnsslab convert file.crx.gz -o file_5min_GE.rnx --interval 300 --systems GE
pygnsslab spp WTZR --date 2024-04-09
pygnsslab spp WTZR --date 2024-04-09 --systems G --ionosphere ionex
pygnsslab ppp WTZR --date 2024-04-09 --systems GE --compare --out wtzr.csv --plot wtzr.png
pygnsslab ppp WTZR --date 2024-04-09 --systems GE --ar --compare    # integer ambiguities
pygnsslab relative WTZZ WTZR --date 2024-04-09 --systems GE --compare   # baseline rover - base
pygnsslab relative rover.rnx base.rnx --base-position X Y Z --mode kinematic --out track.csv
pygnsslab relative rover.rnx base.rnx --base-position X Y Z --mode kinematic --smooth --velocity --out track.kml
pygnsslab relative rover.rnx base.rnx --base-position X Y Z --frequencies 1   # receiver with L1 / E1 only
pygnsslab relative front.rnx rear.rnx --moving-base --length 1.067 --out heading.csv   # two antennas on one vehicle
pygnsslab ins car.obs imu.csv base.obs --imu-axes "y -x z" --lever-arm -0.13 -0.61 -0.12 --out track.csv   # with an IMU
pygnsslab ins car.obs imu.csv --lever-arm 0.31 0 -0.55 --imu-class consumer --vehicle   # without a base station: PPP
pygnsslab relative B.rnx A.rnx --save-baseline net.csv     # collect static baselines ...
pygnsslab adjust net.csv --fix A X Y Z --remove-outliers    # ... and adjust the network
pygnsslab relative WTZS WTZ2 --date 2026-10-12 --systems GER --mode kinematic   # GLONASS ambiguities fixed too
pygnsslab glonass-biases 2026-10-13 --station-file epn.txt -o GLO.BIA.gz --jobs 4   # GLONASS biases for PPP-AR
pygnsslab ppp VIS0 --date 2026-10-13 --systems GER --ar --ac WUM --campaign MGX --solution RAP --glonass-biases GLO.BIA.gz
pygnsslab ppp-uc WTZR --date 2024-04-09 --systems GE --compare           # uncombined, three frequencies
pygnsslab ppp-uc rover.rnx --systems GE --frequencies 1                  # single-frequency receiver
pygnsslab transform X Y Z --from IGS20 --to ETRF2000 --epoch 2024-04-09
pygnsslab ppp-uc WTZR --date 2024-04-09 --mode kinematic --gim --start 2024-04-09T06:00:00 --end 2024-04-09T07:59:30
pygnsslab pwv POTS --date 2026-10-13 --average 30 --plot pwv.png          # water vapour
pygnsslab tec NKLG --date 2026-10-13 --out tec.csv --plot tec.png         # electron content
pygnsslab roti NKLG --date 2026-10-13 --plot roti.png                     # ionospheric disturbances
pygnsslab series MATE --start 2022-12-15 --end 2026-11-15 --every month --dir series --jobs 4 --plot mate.png   # velocity
pygnsslab nrtk MOPS --master BOLG --aux CIMO MSEL PRAT VLFR ENZA GARI --date 2025-11-27 \
    --method fkp --start 2025-11-27T00:00:00 --end 2025-11-27T01:59:30 --compare   # network RTK
pygnsslab nrtk rover.rnx --master BOLG --aux CIMO MSEL PRAT --date 2025-11-27 --method vrs --out track.csv
pygnsslab ppp myfile.rnx --mode kinematic            # products are downloaded for the file's date
pygnsslab ppp myfile.rnx --mode kinematic --no-smoothing --troposphere niell
pygnsslab ppp WTZR --date 2025-11-27 --troposphere gpt2w --compare   # troposphere of versions <= 0.3 (default: VMF3)
pygnsslab ppp myfile.rnx --sp3 a.sp3 --clk a.clk --antex igs20.atx   # or use your own files
```

`--compare` prints the difference to the coordinates of the station in the daily solution of CODE (or that of the EPN, or the IGS20 frame), where available.

```{toctree}
:hidden:
:glob:

*
```
