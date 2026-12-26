"""Station coordinates and antennas of the SINEX_TRO files of CODE."""

import gzip

import numpy as np


def _plain(line):
    """A few files have ", " between all characters."""
    return "".join(c or " " for c in line.rstrip("\n").split(", ")) if line.startswith(", ") else line.rstrip("\n")


def read_tro_sites(path):
    """``coordinates`` (station -> ECEF [m]), ``antennas`` (station -> type)
    and the name of the reference frame."""
    xyz, antenna, frame, block = {}, {}, "", None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("+"):
                block = line.strip()
                if block.startswith("+TROP/SOLUTION"):
                    break
            elif line.startswith("-"):
                block = None
            elif block in ("+SITE/COORDINATES", "+TROP/STA_COORDINATES") and not line.startswith("*"):
                f = _plain(line).split()              # the columns before X and after the frame vary
                at = [i for i, v in enumerate(f) if "." in v][:3]
                xyz[f[0][:4]] = np.array([float(f[i]) for i in at])
                frame = f[at[2] + 1]
            elif block == "+SITE/ANTENNA" and not line.startswith("*"):
                line = _plain(line)
                antenna[line[1:5]] = line[50:70].strip()
    return xyz, antenna, frame


def load_days(downloader, days, jobs=2):
    """day -> result of :func:`read_tro_sites`."""
    from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

    with ThreadPoolExecutor(4) as pool:
        paths = list(pool.map(downloader.tropo, days))
    with ProcessPoolExecutor(jobs) as pool:
        return dict(zip(days, pool.map(read_tro_sites, paths)))
