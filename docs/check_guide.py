"""Run the Python code blocks of docs/guide.md in one namespace.

Needs network access (or a filled cache) because the guide works on real
data:  python docs/check_guide.py
"""

import re
import sys
import time
from pathlib import Path


def main() -> int:
    text = (Path(__file__).parent / "guide.md").read_text()
    blocks = re.findall(r"```python\n(.*?)```", text, flags=re.S)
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
    sys.exit(main())
