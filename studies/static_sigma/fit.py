"""Three models of the real errors of static positions, fitted to the sessions of the development stations.

    python fit.py --out raw        # after "static_sigma.py measure development"; writes results/models.txt

The variance of every component is  k * formal variance + slow ** 2 / (1 + T / T0) + constant ** 2.  The parameters are those with the largest
likelihood if the errors have a normal distribution; the Bayesian information criterion compares models with different numbers of parameters.
Float solutions of one hour are left out: their errors are ten times as large, and the ambiguities dominate them.
"""

import argparse
from pathlib import Path

import numpy as np
import static_sigma as study


def data(raw: Path) -> np.ndarray:
    """Hours, errors and formal variances (east, north, up) of all sessions [mm]."""
    rows = [r for r in study.load("development", raw) if "final" in r]
    out = [(r["hours"], *r["final"], *np.diag(r["final_cov"])) for r in rows if r["fixed"]]
    out += [(r["hours"], *r["float"], *np.diag(r["float_cov"])) for r in rows if "float_cov" in r and r["hours"] > 1]
    return np.array(out)


def variance(par, d) -> np.ndarray:
    """``par``: logarithms of k; slow errors of three components; T0 [h]; constant errors of three components."""
    p = np.exp(par)
    v = p[0] * d[:, 4:7] + p[1:4] ** 2 / (1.0 + d[:, :1] / p[4])
    return v + p[5:8] ** 2 if len(p) > 5 else v


def fit(start, d, free) -> tuple:
    """Search along the axes with steps that become smaller; ``free``: indices of the parameters that change."""
    cost = lambda x: float(np.sum(0.5 * np.log(variance(x, d)) + 0.5 * d[:, 1:4] ** 2 / variance(x, d)))  # noqa: E731
    x, step = np.log(np.array(start, dtype=float)), 0.5
    best = cost(x)
    while step > 1e-3:
        better = False
        for i in free:
            for s in (step, -step):
                y = x.copy()
                y[i] += s
                c = cost(y)
                if c < best - 1e-9:
                    x, best, better = y, c, True
        if not better:
            step /= 2
    return np.exp(x), best


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--out", type=Path, default=Path("raw"))
    d = data(a.parse_args().out)
    lines = [f"{len(d)} sessions with three components.  BIC: smaller is better"]
    for name, start, free in (("constant errors", (6, 2, 3, 6, 1e9), range(4)),
                              ("errors that become smaller", (6, 2, 3, 6, 8), range(5)),
                              ("both", (6, 2, 3, 6, 5, 0.5, 1.5, 3), range(8))):
        p, cost = fit(start, d, free)
        text = f"{name:28s} parameters {len(free)}   BIC {2 * cost + len(free) * np.log(3 * len(d)):8.1f}   correlation time {30 * p[0]:4.0f} s   slow {p[1]:.2f} / {p[2]:.2f} / {p[3]:.2f} mm"
        lines.append(text + (f"   half variance after {p[4]:.1f} h" if p[4] < 1e6 else "") + (f"   constant {p[5]:.2f} / {p[6]:.2f} / {p[7]:.2f} mm" if len(p) > 5 else ""))
    (study.HERE / "results" / "models.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
