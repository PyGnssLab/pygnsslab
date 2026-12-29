"""RTKLIB (rnx2rtkp) with the same input files as pygnsslab.

Two versions: ``rnx2rtkp`` of RTKLIB 2.4.3 b34 (T. Takasu, the package of Ubuntu), and ``rnx2rtkp-ex``, the program of the same name
from RTKLIB-EX ("demo5", https://github.com/rtklibexplorer/RTKLIB), which must be compiled and renamed.

``Inputs`` writes plain files that RTKLIB can read, ``solve`` runs one solution and returns its epochs.
"""

import subprocess
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from pygnsslab import io
from pygnsslab.constants import C
from pygnsslab.io.common import read_lines
from pygnsslab.io.hatanaka import crx_to_rnx_lines, is_crinex

#: options of all solutions; everything that is not named keeps the default of RTKLIB
COMMON = {
    "pos1-elmask": 10, "pos1-tidecorr": "otl", "out-solformat": "xyz", "out-outhead": "off", "out-outopt": "off", "out-timesys": "gpst",
    "out-timeform": "tow", "out-timendec": 3, "out-solstatic": "all", "ant1-anttype": "*", "ant2-anttype": "*",
}
#: baselines: the troposphere and ionosphere of the manual for short and for long baselines, and two ways to resolve the ambiguities
BASELINE = {
    "simple": {"pos1-ionoopt": "brdc", "pos1-tropopt": "saas", "pos2-armode": "continuous"},
    "simple, hold": {"pos1-ionoopt": "brdc", "pos1-tropopt": "saas", "pos2-armode": "fix-and-hold"},
    "estimated": {"pos1-ionoopt": "est-stec", "pos1-tropopt": "est-ztd", "pos2-armode": "continuous"},
    "estimated, hold": {"pos1-ionoopt": "est-stec", "pos1-tropopt": "est-ztd", "pos2-armode": "fix-and-hold"},
}
PPP = {
    "pos1-ionoopt": "dual-freq", "pos1-tropopt": "est-ztdgrad", "pos1-sateph": "precise", "pos1-posopt1": "on", "pos1-posopt2": "on",
    "pos1-posopt3": "on", "pos1-frequency": "l1+2+3",
}
SINGLE = {"one frequency": {"pos1-ionoopt": "brdc", "pos1-tropopt": "saas"}, "two frequencies": {"pos1-ionoopt": "dual-freq", "pos1-tropopt": "saas"}}
#: the two versions name some values differently
NAMES_EX = {("pos1-tidecorr", "otl"): "solid+otl+spole", ("pos1-frequency", "l1+2"): "l1+l2", ("pos1-frequency", "l1+2+3"): "l1+l2+l5"}
NAVSYS = {"G": 1, "R": 4, "E": 8, "J": 16, "C": 32}


@dataclass
class Solution:
    """Epochs of a ``.pos`` file: GPS time, Earth-fixed position, quality (1 fixed, 2 float, 5 single, 6 PPP), satellites, sigma (3D) [m]."""

    epochs: np.ndarray
    xyz: np.ndarray
    quality: np.ndarray
    n_sat: np.ndarray
    sigma: np.ndarray
    seconds: float = 0.0


def read_pos(text: str) -> Solution:
    rows = [r.split()[:15] for r in text.splitlines() if r[:1] not in ("%", "") and len(r.split()) >= 13]
    v = np.array(rows, dtype=float).reshape(len(rows), -1)
    if not len(v):
        v = np.zeros((0, 13))
    t = np.datetime64("1980-01-06T00:00:00", "ns") + (v[:, 0].astype(np.int64) * 604800000 + np.round(v[:, 1] * 1000).astype(np.int64)).astype("timedelta64[ms]")
    return Solution(t, v[:, 2:5], v[:, 5].astype(int), v[:, 6].astype(int), np.linalg.norm(v[:, 7:10], axis=1))


class Inputs:
    """Folder with the files of a day as RTKLIB needs them."""

    def __init__(self, folder: Path):
        self.folder = Path(folder)
        self.folder.mkdir(parents=True, exist_ok=True)

    def _write(self, name: str, make) -> Path:
        """Files are written once; several processes may want the same one."""
        out = self.folder / name
        if not out.exists():
            with tempfile.NamedTemporaryFile("w", dir=self.folder, delete=False, encoding="latin1", errors="replace", newline="\n") as part:
                part.write(make())
            Path(part.name).replace(out)
        return out

    def plain(self, source, name: str) -> Path:
        """Decompressed copy, observations also without Hatanaka compression."""
        def make():
            lines = read_lines(source)
            return "\n".join(crx_to_rnx_lines(lines) if is_crinex(lines) else lines) + "\n"
        return self._write(name, make)

    def differential_biases(self, osb, date: str) -> Path:
        """P1-C1 of the GPS satellites from the biases of the product, in the format that RTKLIB reads."""
        def make():
            bias = io.read_bias(osb)
            t = np.datetime64(date + "T12:00:00", "ns")
            lines = [f"CODE'S MONTHLY GPS P1-C1 DCB SOLUTION, YEAR {date[:4]}, MONTH {date[5:7]}", "-" * 80, "",
                     "DIFFERENTIAL (P1-C1) CODE BIASES FOR SATELLITES AND RECEIVERS:", "", "PRN / STATION NAME        VALUE (NS)  RMS (NS)",
                     "***   ****************    *****.***   *****.***"]
            for n in range(1, 33):
                a, b = (bias.code_osb(f"G{n:02d}", c, t) for c in ("C1W", "C1C"))      # [m]
                if a is not None and b is not None:
                    lines.append(f"G{n:02d}{(a - b) / C * 1e9:32.3f}{0.005:12.3f}")
            return "\n".join(lines) + "\n"
        return self._write("P1C1.DCB", make)

    def loading(self, blq, stations: dict) -> Path:
        """Ocean loading of the stations, under the names that stand in the observation files (``{name in the file: station}``)."""
        def make():
            lines, out = read_lines(blq), []
            for name, station in stations.items():
                k = next((i for i, x in enumerate(lines) if x[:2] == "  " and x.split() and x.split()[0].upper() == station), None)
                if k is not None:
                    rows = [x for x in lines[k + 1:k + 12] if not x.startswith("$$")][:6]
                    out += [f"  {name}"] + rows
            return "\n".join(out) + "\n$$ END OF TABLE\n"
        return self._write("loading_" + "_".join(stations) + ".blq", make)


def solve(files, options: dict, start=None, end=None, interval=None, program: str = "rnx2rtkp", timeout: float = 1800.0) -> Solution:
    """One run.  ``files``: observations of the rover, then of the base, navigation, orbits, clocks; ``options``: as in a configuration file."""
    with tempfile.TemporaryDirectory() as tmp:
        conf, out = Path(tmp) / "options.conf", Path(tmp) / "out.pos"
        values = {**COMMON, **options}
        if program.endswith("-ex"):
            values = {k: NAMES_EX.get((k, v), v) for k, v in values.items()}
        conf.write_text("".join(f"{k:20s}={v}\n" for k, v in values.items()))
        call = [program, "-k", str(conf), "-o", str(out)]
        for flag, t in (("-ts", start), ("-te", end)):
            if t is not None:
                day, clock = str(np.datetime64(t, "s")).split("T")
                call += [flag, day.replace("-", "/"), clock]
        if interval:
            call += ["-ti", str(interval)]
        t0 = time.time()
        done = subprocess.run(call + [str(f) for f in files], capture_output=True, text=True, errors="replace", timeout=timeout)
        if not out.exists():
            raise RuntimeError(f"RTKLIB gave no result: {done.stderr[-300:]}")
        sol = read_pos(out.read_text())
        sol.seconds = time.time() - t0
        return sol


def navsys(systems: str) -> int:
    return sum(NAVSYS[s] for s in systems)

def configuration(path) -> dict:
    """Options of a configuration file, without those of the output."""
    lines = (x.partition("#")[0].partition("=") for x in Path(path).read_text().splitlines() if "=" in x.partition("#")[0])
    return {k.strip(): v.strip() for k, _, v in lines if not k.startswith(("out-", "file-", "ant"))}
