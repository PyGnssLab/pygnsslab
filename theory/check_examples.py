"""Run the Python examples of the theory book and compare what they print.

The examples of a chapter and then the programs in the solutions of its
exercises run in one namespace, block by block.  A block of ``text`` that
follows a block of ``python`` is the expected output.

    python theory/check_examples.py            # all chapters
    python theory/check_examples.py 07 08      # these chapters
    python theory/check_examples.py --write 07 # put the real output into the text
"""

import contextlib
import io
import re
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).parent
SOLUTIONS = HERE / "appendix-d-solutions.md"
BLOCK = re.compile(r"```python\n(.*?)```(?:\n+```text\n(.*?)```)?", flags=re.S)


NUMBER = re.compile(r"(?<![\w.])[-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?")


def same(printed: str, expected: str) -> bool:
    """Whether two outputs agree: the same words, and numbers that differ by
    not more than one unit of the last decimal (processors and versions of NumPy
    round differently); whole numbers are equal.  Spaces do not count: a zero
    printed as ``-0.`` moves the columns of an array."""
    words = [re.sub(r"\s+", "", NUMBER.sub("#", text)) for text in (printed, expected)]
    if words[0] != words[1]:
        return False
    for a, b in zip(NUMBER.findall(printed), NUMBER.findall(expected)):
        (da, _, _), (db, _, power) = a.lower().partition("e"), b.lower().partition("e")
        decimals = max(len(d.partition(".")[2]) for d in (da, db))
        unit = 1.01 * 10.0 ** (int(power or 0) - decimals) if decimals else 0.0
        if abs(float(a) - float(b)) > max(unit, 1e-9 * abs(float(b))):
            return False
    return True


def run(text: str, name: str, namespace: dict, write: bool):
    """Text with the real outputs (if ``write``), number of examples, failures."""
    failures, count, out, last = 0, 0, [], 0
    for m in BLOCK.finditer(text):
        count += 1
        code, expected = m.groups()
        buffer = io.StringIO()
        try:
            with contextlib.redirect_stdout(buffer):
                exec(compile(code, f"{name} example {count}", "exec"), namespace)
        except Exception as exc:
            print(f"{name} example {count} failed: {type(exc).__name__}: {exc}")
            failures += 1
            continue
        printed = buffer.getvalue()
        if not same(printed, expected or "") or (write and printed.rstrip() != (expected or "").rstrip()):
            if write:
                out.append(text[last:m.start()] + f"```python\n{code}```" + (f"\n\n```text\n{printed.rstrip()}\n```" if printed.strip() else ""))
                last = m.end()
            else:
                print(f"{name} example {count} prints\n{printed}instead of\n{expected or 'nothing'}")
                failures += 1
    return "".join(out) + text[last:], count, failures


def check(path: Path, write: bool = False) -> int:
    namespace: dict = {"__name__": "__example__"}
    text = path.read_text(encoding="utf-8")
    new, count, failures = run(text, path.name, namespace, write)
    if new != text:
        path.write_text(new, encoding="utf-8")
    message = f"{path.name}: {count} examples"
    number = re.match(r"(\d+)-", path.name)
    if number and SOLUTIONS.exists():
        everything = SOLUTIONS.read_text(encoding="utf-8")
        part = re.search(rf"^## Chapter {int(number[1])}\n.*?(?=^## Chapter |\Z)", everything, flags=re.S | re.M)
        if part:
            new, more, wrong = run(part[0], f"solutions of chapter {int(number[1])}", namespace, write)
            if new != part[0]:
                SOLUTIONS.write_text(everything[:part.start()] + new + everything[part.end():], encoding="utf-8")
            failures += wrong
            message += f", {more} in the solutions" if more else ""
    print(message + (f", {failures} FAILED" if failures else ""))
    return failures


def main() -> int:
    warnings.filterwarnings("error", ".*in version 2.0", FutureWarning)  # the book shows the new names
    write = "--write" in sys.argv
    wanted = [a for a in sys.argv[1:] if a != "--write"]
    files = sorted(p for p in HERE.glob("*.md") if p.name != "README.md" and p != SOLUTIONS
                   and (not wanted or any(p.name.startswith(w) for w in wanted)))
    return 1 if sum(check(p, write) for p in files) else 0


if __name__ == "__main__":
    sys.exit(main())
