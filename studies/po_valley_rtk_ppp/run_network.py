"""Network solution of each day: ambiguities between the master and the
auxiliary stations fixed with known coordinates, corrections derived.

The user station is processed as an additional "check" station: its
corrections are the true errors of the baseline master - user, against
which the interpolated corrections are compared (they are never used for
positioning).

    python studies/po_valley_rtk_ppp/run_network.py 329 330 331
"""

import pickle
import sys
import time
import warnings

import study as S
from pygnsslab.positioning.network import NetworkConfig, network_corrections

warnings.filterwarnings("ignore", category=RuntimeWarning)


def main(doy: int) -> None:
    crd = S.reference(doy)
    master = S.observations(S.MASTER, doy)
    aux = {s: S.observations(s, doy) for s in S.AUX + [S.ROVER]}
    t0 = time.time()
    cfg = NetworkConfig(systems=S.SYSTEMS, bands=dict(S.DUAL_BANDS), elevation_mask=S.ELEVATION_MASK)
    nc = network_corrections(master, aux, crd, S.broadcast(doy), S.antex(), S.gpt(), cfg)
    print(doy, f"{time.time() - t0:.0f} s", nc.info["baselines"], flush=True)
    S.CACHE.mkdir(parents=True, exist_ok=True)
    with open(S.CACHE / f"network_{doy}.pkl", "wb") as fh:
        pickle.dump(nc, fh)


if __name__ == "__main__":
    for a in sys.argv[1:] or S.DOYS:
        main(int(a))
