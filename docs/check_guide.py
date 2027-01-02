"""Run the Python examples of the guide: every page on its own, as a reader would.

Needs network access (or a filled cache) because the guide works on real data:

python docs/check_guide.py             # all pages, several at the same time
python docs/check_guide.py spp ppp     # only these

Files that the examples write go to a temporary directory.
"""

import contextlib
import io
import os
import re
import sys
import tempfile
import time
import traceback
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

GUIDE = Path(__file__).resolve().with_name("guide")


def blocks(page: str) -> list:
    return re.findall(r"(?ms)^```python\n(.*?)^```$", (GUIDE / f"{page}.md").read_text(encoding="utf-8"))


def run(page: str):
    """(page, number of examples, seconds, text of the error)."""
    start, printed, namespace, n = time.time(), io.StringIO(), {}, 0
    warnings.filterwarnings("error", ".*in version 2.0", FutureWarning)                    # the guide shows the new names
    with tempfile.TemporaryDirectory() as directory, contextlib.redirect_stdout(printed):
        os.chdir(directory)
        try:
            for n, code in enumerate(blocks(page), 1):
                exec(compile(code, f"{page}.md, example {n}", "exec"), namespace)
        except Exception:  # report which example failed
            return page, n, time.time() - start, f"{code}\n{traceback.format_exc()}"
        finally:
            os.chdir(GUIDE)
    return page, n, time.time() - start, ""


def main(pages) -> int:
    pages = pages or sorted(p.stem for p in GUIDE.glob("*.md"))
    failed = total = 0
    with ProcessPoolExecutor(min(4, os.cpu_count() or 1)) as pool:
        for page, n, seconds, error in pool.map(run, pages):
            total += n
            failed += bool(error)
            print(f"{page}: {'example ' + str(n) + ' FAILED' if error else str(n) + ' examples'} ({seconds:.0f} s)\n{error}".rstrip(), flush=True)
    print(f"{total} examples on {len(pages)} pages, {failed} pages failed")
    return bool(failed)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
