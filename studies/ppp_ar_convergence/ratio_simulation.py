"""Critical values of the fixed failure-rate ratio test by simulation.

Float ambiguities are drawn from covariance matrices of real PPP epochs of
the development group (scaled to a given success rate), resolved by integer
least squares, and the ratio is determined that only 0.1 % of the samples
exceed with wrong integers.  The table is the one in
:func:`pygnsslab.positioning.lambda_ar.fixed_failure_ratio`.  Needs a C
compiler (``ratio_simulation.c``)::

    python ratio_simulation.py --samples 100000
"""

import argparse
import multiprocessing as mp
import subprocess
import tempfile
from math import erf, sqrt
from pathlib import Path

import benchmark as bm
import numpy as np

from pygnsslab.positioning import ambiguity, lambda_ar

SIZES = (4, 6, 8, 11, 15, 20, 26, 33, 42)
SUCCESS = (0.90, 0.97, 0.99, 0.997, 0.999, 0.9997)
VARIANTS = ("a=if:fast=1", "b=uc:fast=1,systems=GE", "c=uc:fast=1,systems=GE,frequencies=2", "d=uc:fast=1")


def _models(task):
    """Decorrelated covariance matrices of some epochs of one session."""
    out, count, original = [], [0], ambiguity.partial_lambda

    def spy(a, q, *args, **kw):
        count[0] += 1
        if count[0] % 23 == 7:
            _, low, d = lambda_ar.decorrelate(np.asarray(q))
            out.append((low, d))
        return original(a, q, *args, **kw)

    ambiguity.partial_lambda = spy
    try:
        bm.run_session(task)
    finally:
        ambiguity.partial_lambda = original
    return out


def success_rate(d):
    return float(np.prod([erf(1.0 / (2.0 * sqrt(2.0 * v))) for v in d]))


def _critical(task):
    program, samples, n, target, low, d, seed = task
    text = f"{n} {samples} {seed}\n" + "\n".join(" ".join(f"{v:.17g}" for v in row) for row in [*low, d]) + "\n"
    wrong = subprocess.run([program], input=text, capture_output=True, text=True, check=True).stdout.split("\n")[0]
    wrong = np.sort(np.array(wrong.split()[1:], dtype=float))[::-1]
    k = int(0.001 * samples)
    return n, target, float(wrong[k]) if wrong.size > k else 1.0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", type=int, default=100000)
    ap.add_argument("--models", type=int, default=10, help="covariance matrices per size")
    args = ap.parse_args()
    cache = Path(bm.os.environ.get("PYGNSSLAB_DATA", "data")) / "benchmark"
    bm._DATA.update(bm.load_inputs("dev", cache))
    bm._DATA["tracks"] = bm.day_tracks("dev", cache, mp.cpu_count())
    sessions = [(bm.parse_variant(v), key, mode, float(s + 5 * i), 1.0) for v in VARIANTS
                for i, key in enumerate(bm._DATA["stations"]) for mode, s in (("static", 3), ("kinematic", 1))]
    ctx = mp.get_context("fork")
    with ctx.Pool() as pool:
        models = [m for r in pool.map(_models, sessions, chunksize=1) for m in r]
    rng = np.random.default_rng(4)
    with tempfile.TemporaryDirectory() as tmp:
        program = str(Path(tmp) / "ratio")
        subprocess.run(["cc", "-O3", "-o", program, str(Path(__file__).with_suffix(".c")), "-lm"], check=True)
        tasks = []
        for n in SIZES:
            usable = [m for m in models if m[1].size >= n]
            for i in rng.permutation(len(usable))[: args.models]:
                low, d = usable[i][0][-n:, -n:], usable[i][1][-n:]
                for target in SUCCESS:
                    lo, hi = 1e-4, 1e4             # scale of the variances for this success rate
                    for _ in range(60):
                        mid = sqrt(lo * hi)
                        lo, hi = (mid, hi) if success_rate(d * mid) > target else (lo, mid)
                    tasks.append((program, args.samples, n, target, low, d * lo, int(rng.integers(1 << 30))))
        with ctx.Pool() as pool:
            res = pool.map(_critical, tasks, chunksize=1)
    print(f"{len(tasks)} simulations; upper quartile of the models")
    print("size  " + " ".join(f"{p:6.4f}" for p in SUCCESS))
    for n in SIZES:
        print(f"{n:4d}  " + " ".join(f"{np.percentile([c for m, p, c in res if m == n and p == q], 75):6.2f}" for q in SUCCESS))


if __name__ == "__main__":
    main()
