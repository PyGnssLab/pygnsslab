"""The program of the accuracy table (studies/accuracy_matrix): statistics and comparison of two tables."""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

FOLDER = Path(__file__).parents[1] / "studies" / "accuracy_matrix"


@pytest.fixture(scope="module")
def matrix():
    spec = importlib.util.spec_from_file_location("accuracy_matrix", FOLDER / "matrix.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _raw(folder, errors, failed=False):
    rows = [dict(cell="ppp G fixed", mode="static 24 h", place=p, date="2026-01-21", start="", enu=e, fixed=True) for p, e in errors.items()]
    rows.append(dict(cell="ppp G fixed", mode="kinematic 24 h", place="DLF1", date="2026-01-21", start="", rms=[3.0, 4.0, 12.0], fixed=0.9, epochs=1.0, beyond=0.01))
    if failed:
        rows[0] = dict(cell="ppp G fixed", mode="static 24 h", place=rows[0]["place"], date="2026-01-21", start="", error="ValueError")
    folder.mkdir()
    (folder / "a.jsonl").write_text("".join(json.dumps(r) + "\n" for r in rows))
    return folder


def test_table_and_comparison(matrix, tmp_path):
    old = matrix.collect(_raw(tmp_path / "old", {"DLF1": [3.0, 0.0, 10.0], "ALIC": [0.0, 4.0, 0.0]}))
    new = matrix.collect(_raw(tmp_path / "new", {"DLF1": [3.0, 0.0, 14.0], "ALIC": [0.0, 4.0, 0.05]}))
    s = matrix._statistics(old["results"]["ppp G fixed"]["static 24 h"])
    assert s["n"] == 2 and s["rms"] == pytest.approx([3 / np.sqrt(2), 4 / np.sqrt(2), 10 / np.sqrt(2)])
    text = matrix.table(old)
    assert "| ppp G fixed | 3.5 / 5.0 | 2.1 / 2.8 / 7.1 | 100 % |\n" in text
    assert "| ppp G fixed | 5.0 / 12.0 | 3.0 / 4.0 / 12.0 | 90 % | 100.0 % | 1.0 % |\n" in text
    assert matrix.compare(old, old) == []
    (row,) = matrix.compare(old, new)
    assert (row["part"], row["better"], row["worse"]) == ("up", 0, 1)
    lost = matrix.collect(_raw(tmp_path / "lost", {"DLF1": [3.0, 0.0, 10.0], "ALIC": [0.0, 4.0, 0.0]}, failed=True))
    assert "1 of 2 without result" in matrix.table(lost)
    assert any(r["part"] == "failed" and r["new"] == 1 for r in matrix.compare(old, lost))


def test_published_tables(matrix):
    """Tables of the releases name rows, stations and days that the program knows."""
    for path in (FOLDER / "results").glob("*.json"):
        data = json.loads(path.read_text())
        for name, modes in data["results"].items():
            assert name in {**matrix.CELLS, **matrix.RELATIVE_CELLS}
            for runs in modes.values():
                for key in runs:
                    place, day = key.split()[:2]
                    assert day in {**matrix.STATIONS, **matrix.BASELINES}[place]
