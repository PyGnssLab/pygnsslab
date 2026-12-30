"""Run the Python code blocks of docs/guide.md in one namespace.

Needs network access (or a filled cache) because the guide works on real
data:  python docs/check_guide.py
Files that the examples write go to a temporary directory.
"""

import os
import re
import sys
import tempfile
import time
import warnings
from pathlib import Path


GUIDE = Path(__file__).resolve().with_name("guide.md")


def main() -> int:
    text = GUIDE.read_text()
    blocks = re.findall(r"```python\n(.*?)```", text, flags=re.S)
    warnings.filterwarnings("error", ".*in version 2.0", FutureWarning)  # the guide shows the new names
    namespace: dict = {}
    for n, code in enumerate(blocks, 1):
        t0 = time.time()
        try:
            exec(compile(code, f"guide.md block {n}", "exec"), namespace)
        except Exception as exc:  # report which block failed
            print(f"block {n} FAILED: {type(exc).__name__}: {exc}\n{code}")
            return 1
        print(f"block {n} ok ({time.time() - t0:.1f} s)")
    print(f"{len(blocks)} code blocks ran")
    return 0


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        here = os.getcwd()
        os.chdir(directory)
        try:
            code = main()
        finally:
            os.chdir(here)
    sys.exit(code)
