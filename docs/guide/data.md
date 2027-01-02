# Getting data

`Downloader` fetches files into a cache directory (`~/.pygnsslab`, or
`$PYGNSSLAB_DATA`, or the path you pass) and returns their paths. Files that
are already there are not downloaded again.

```python
from pygnsslab.download import Downloader

dl = Downloader()
day = "2024-04-09"
obs_file = dl.obs("WTZR", day)                 # daily 30 s observation file
nav_file = dl.nav(day)                         # merged multi-GNSS broadcast ephemerides
products = dl.ppp_products(day, ac="COD")      # dict: sp3 (list), clk, erp, bias, antex
ionex_file = dl.ionex(day)                     # CODE global ionosphere map
gpt_file = dl.gpt_grid()                       # GPT2w troposphere grid (gpt_grid(5, "gpt3") for GPT3)
vmf3_files = dl.vmf3_grids(day)                # VMF3 + gradient grids of the day (00 UT .. next 00 UT)
epn_file = dl.euref_sinex(day)                 # EPN daily combined coordinates (European stations)
```

Product lines are selected with `ac` (analysis centre, e.g. `"COD"`,
`"IGS"`), `campaign` (`"OPS"` or `"MGX"`) and `solution` (`"FIN"`, `"RAP"`,
`"ULT"`). CODE's operational solution covers GPS, GLONASS and Galileo; its
MGEX solution adds BeiDou and QZSS. Dates before GPS week 2238 use the
legacy file names automatically.

NASA CDDIS needs an Earthdata account; put the credentials for
`urs.earthdata.nasa.gov` into `~/.netrc` or into the environment variables
`EARTHDATA_USERNAME` and `EARTHDATA_PASSWORD`. Products of analysis centres
other than CODE and the IGS (e.g. `ac="WUM"`) are then taken from CDDIS
automatically; `source="cddis"` forces it for the others.

## If a server does not answer

Public archives are sometimes overloaded or out of service. A server that gives no answer is asked four times, with pauses of some seconds.
Then there is an error that names it:

```
error: igs.bkg.bund.de does not answer (Remote end closed connection without response). Try again later, ...
```

- This is different from `no observation file found for ABCD on 2024-100 (bkg)`: there the server did answer, and the station, the day or the name is wrong.
- Files that were complete before are in the cache and are not downloaded again.
- Observations and broadcast ephemerides are at NASA CDDIS as well (login as above): `Downloader(archive="cddis")`, or `--archive cddis` on the command line.
- If a program can go on without the file, a warning says what is missing.
