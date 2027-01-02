# Installation

pygnsslab needs Python 3.10 or newer. It is tested on Linux, Windows and macOS.

```bash
pip install "pygnsslab[all]"     # with matplotlib and pandas
pip install pygnsslab            # needs only NumPy
```

matplotlib is used for the figures, pandas only for the `to_dataframe()` functions.

Check it:

```bash
pygnsslab --version
```

## Where the files go

Data and products are downloaded once and kept in the folder `.pygnsslab` in your home directory. The environment variable `PYGNSSLAB_DATA`
or the option `--cache` names another folder.

## Access to NASA CDDIS (optional)

Most data come from archives without a login. The best products for integer ambiguities in PPP (Wuhan University) are at NASA CDDIS, which
needs a free [Earthdata account](https://urs.earthdata.nasa.gov/). Put user name and password into the file `.netrc` in your home directory:

```
machine urs.earthdata.nasa.gov login YOUR_NAME password YOUR_PASSWORD
```

or into the environment variables `EARTHDATA_USERNAME` and `EARTHDATA_PASSWORD`. Without them pygnsslab takes the products of CODE, which allow
integer ambiguities for GPS and Galileo.

## The state of the development

Changes that are not released yet:

```bash
pip install "pygnsslab[all] @ git+https://github.com/PyGnssLab/pygnsslab.git"
```

To work on the code:

```bash
git clone https://github.com/PyGnssLab/pygnsslab.git
cd pygnsslab
pip install -e ".[dev]"
pytest
```
