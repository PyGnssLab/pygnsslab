"""Own corrections and station displacements in the positioning engines
(:data:`pygnsslab.extensions.corrections`, :data:`pygnsslab.extensions.displacements`)."""

from __future__ import annotations

from typing import Callable, List, Optional, Sequence, Tuple

import numpy as np

from .. import extensions


def functions(registry: "extensions.Registry", items) -> List[Callable]:
    """The functions for names, functions or one of them."""
    if items is None or items == "":
        return []
    if isinstance(items, str) or callable(items):
        items = [items]
    return [registry.resolve(i) for i in items]


def displacement(items: Sequence[Callable], t, xyz) -> np.ndarray:
    """Sum of the displacements of a station [m]."""
    out = np.zeros(3)
    for f in items:
        out = out + np.asarray(f(t, np.array(xyz)), dtype=float)
    return out


def corrections(items: Sequence[Callable], t, sats, az, el, freq) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    """Corrections of code and phase [m], each (n_sats, n_bands) like
    ``freq``; ``None`` without own corrections.  Values that are not finite
    count as zero."""
    if not items:
        return None
    freq = np.asarray(freq, dtype=float)
    out = []
    for kind in ("code", "phase"):
        total = np.zeros(freq.shape)
        for f in items:
            for b in range(freq.shape[1]):
                value = f(t, sats, az, el, freq[:, b], kind)
                if value is not None:
                    total[:, b] += np.nan_to_num(np.broadcast_to(np.asarray(value, dtype=float), (len(sats),)))
        out.append(total)
    return out[0], out[1]
