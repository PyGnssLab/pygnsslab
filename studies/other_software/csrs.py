"""Files for the online service CSRS-PPP, and its results.

    python csrs.py prepare DIR         the 12 observation files, unchanged
"""

import argparse
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "accuracy_matrix"))

import matrix  # noqa: E402
from pygnsslab.download import Downloader  # noqa: E402


def prepare(folder: Path) -> None:
    dl = Downloader()
    folder.mkdir(parents=True, exist_ok=True)
    for station, days in matrix.STATIONS.items():
        source = Path(dl.obs(station, days[0]))
        shutil.copy(source, folder / source.name)
        print(source.name, f"{source.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("step", choices=("prepare",))
    a.add_argument("folder", type=Path)
    args = a.parse_args()
    prepare(args.folder)
