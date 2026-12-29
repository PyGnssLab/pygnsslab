"""All solutions of the user station, session by session.

For every two-hour session (kinematic processing, cold start) of each day:

* single-baseline RTK to each reference station (broadcast orbits),
* network RTK: VRS, FKP and MAC from the network solution of
  ``run_network.py`` (master BOLG, broadcast orbits),
* PPP float and PPP-AR with the ionosphere-free engine,
* uncombined PPP-AR with two and three frequencies, with and without the
  global ionosphere map (Wuhan rapid products with all-frequency OSB).

The errors with respect to the EPN SINEX coordinates are stored per epoch
in ``results/epochs_<doy>_<group>.npz``.

    python studies/po_valley_rtk_ppp/run_solutions.py rtk|nrtk|ppp [doy ...]
"""

import pickle
import sys
import time
import warnings

import numpy as np

import study as S
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.positioning.ambiguity import ARConfig
from pygnsslab.positioning.network import NetworkCorrections, corrected_master, virtual_station
from pygnsslab.positioning.ppp import PPPConfig, ppp
from pygnsslab.positioning.ppp_uc import UCPPPConfig, ppp_uc
from pygnsslab.positioning.relative import RelativeConfig, relative
from pygnsslab.positioning.spp import SPPConfig, spp

warnings.filterwarnings("ignore", category=RuntimeWarning)

RTK = RelativeConfig(systems=S.SYSTEMS, mode="kinematic", elevation_mask=S.ELEVATION_MASK, bands=dict(S.DUAL_BANDS))
#: network RTK: the corrections contain the troposphere; what is left of
#: the ionosphere is the interpolation error, a few centimetres whatever
#: the distance to the master
NRTK = RelativeConfig(systems=S.SYSTEMS, mode="kinematic", elevation_mask=S.ELEVATION_MASK, bands=dict(S.DUAL_BANDS),
                      estimate_troposphere=False, estimate_ionosphere=True, iono_sigma_ppm=0.0, iono_sigma_floor=0.02)
AR = ARConfig(min_arc_time=120.0)
PPP_KW = dict(systems=S.SYSTEMS, mode="kinematic", elevation_mask=S.ELEVATION_MASK, smoothing=False)
# iono_noise: the default at the time of the study (now 2e-2)
UC_KW = dict(systems=S.SYSTEMS, mode="kinematic", elevation_mask=S.ELEVATION_MASK, ar=AR, iono_noise=4e-3)
TRIPLE = {"G": ("1", "2", "5"), "E": ("1", "5", "7")}
TRIPLE_E = {"G": ("1", "2"), "E": ("1", "5", "7")}

GROUPS = {
    "rtk": [f"RTK {b}" for b in S.BASES],
    "nrtk": ["NRTK VRS", "NRTK FKP", "NRTK MAC"],
    "ppp": ["PPP float", "PPP-AR", "UC-PPP-AR 2f", "UC-PPP-AR 3f", "UC-PPP-AR 3f+GIM", "UC-PPP-AR 3f(E)+GIM"],
}
METHODS = [m for g in GROUPS.values() for m in g]


def user_network(nc: NetworkCorrections) -> NetworkCorrections:
    """The network without the check station (the user)."""
    keep = [i for i, s in enumerate(nc.stations) if s != S.ROVER]
    return NetworkCorrections(nc.master, nc.master_xyz, [nc.stations[i] for i in keep], nc.xyz[keep],
                              nc.epochs, nc.sats, nc.bands, nc.freq, nc.values[keep])


def solve(method, rover, doy, t0, t1, net, crd):
    """One solution of one session."""
    if method.startswith("RTK "):
        b = method.split()[1]
        base = S.observations(b, doy).select(start=t0, end=t1)
        return relative(rover, base, S.broadcast(doy), crd[b], S.antex(), RTK, S.gpt())
    if method.startswith("NRTK"):
        kind = method.split()[1].lower()
        master = S.observations(S.MASTER, doy).select(start=t0, end=t1)
        if kind == "vrs":
            # the virtual station at the rover's first single-point position
            s0 = spp(rover.select(end=t0 + np.timedelta64(300, "s")), S.broadcast(doy), config=SPPConfig(systems=S.SYSTEMS))
            xv = s0.mean_position()
            base = virtual_station(master, net, xv, S.broadcast(doy), S.antex(), S.gpt())
            return relative(rover, base, S.broadcast(doy), xv, S.antex(), NRTK, S.gpt())
        # FKP and MAC: the rover applies the corrections for its position
        # (here its single-point position at the start)
        s0 = spp(rover.select(end=t0 + np.timedelta64(300, "s")), S.broadcast(doy), config=SPPConfig(systems=S.SYSTEMS))
        base = corrected_master(master, net, s0.mean_position(), kind)
        return relative(rover, base, S.broadcast(doy), crd[S.MASTER], S.antex(), NRTK, S.gpt())
    P = S.precise(doy)
    if method == "PPP float":
        return ppp(rover, P.ephemeris, P.antex, P.bias, P.erp, config=PPPConfig(**PPP_KW), troposphere=S.gpt(), attitude=P.attitude)
    if method == "PPP-AR":
        cfg = PPPConfig(**PPP_KW, ambiguity_resolution=True, ar=AR)
        return ppp(rover, P.ephemeris, P.antex, P.bias, P.erp, config=cfg, troposphere=S.gpt(), attitude=P.attitude)
    ionex = S.ionosphere_map(doy) if "GIM" in method else None
    if "2f" in method:
        cfg = UCPPPConfig(**UC_KW, frequencies=2, bands=dict(S.DUAL_BANDS))
    elif "3f(E)" in method:
        cfg = UCPPPConfig(**UC_KW, frequencies=3, bands=dict(TRIPLE_E))
    else:
        cfg = UCPPPConfig(**UC_KW, frequencies=3, bands=dict(TRIPLE))
    return ppp_uc(rover, P.ephemeris, P.antex, P.bias, P.erp, config=cfg, troposphere=S.gpt(), attitude=P.attitude, ionex=ionex)


def main(doy: int, group: str) -> None:
    methods = GROUPS[group]
    crd = S.reference(doy)
    x = crd[S.ROVER]
    lat, lon, _ = ecef_to_geodetic(x)
    net = None
    if group == "nrtk":
        with open(S.CACHE / f"network_{doy}.pkl", "rb") as fh:
            net = user_network(pickle.load(fh))
    rover_day = S.observations(S.ROVER, doy)
    sess = list(S.sessions(doy))
    n_ep = S.SESSION_HOURS * 120
    out = {m: dict(enu=np.full((len(sess), n_ep, 3), np.nan), fixed=np.zeros((len(sess), n_ep), bool),
                   nsat=np.zeros((len(sess), n_ep), np.int16), runtime=np.zeros(len(sess))) for m in methods}
    for i, (t0, t1) in enumerate(sess):
        rover = rover_day.select(start=t0, end=t1)
        for m in methods:
            tt = time.time()
            try:
                sol = solve(m, rover, doy, t0, t1, net, crd)
            except Exception as exc:  # noqa: BLE001 - keep the other solutions
                print(doy, i, m, "FAILED", repr(exc)[:200], flush=True)
                continue
            k = ((sol.epochs - t0) / np.timedelta64(30, "s")).astype(int)
            ok = sol.valid & (k >= 0) & (k < n_ep)
            out[m]["enu"][i, k[ok]] = ecef_to_enu(sol.xyz[ok] - x, lat, lon)
            fx = sol.extra.get("fixed")
            if fx is not None:
                out[m]["fixed"][i, k[ok]] = fx[ok]
            out[m]["nsat"][i, k[ok]] = sol.n_sat[ok]
            out[m]["runtime"][i] = time.time() - tt
            f = out[m]["fixed"][i]
            h = np.hypot(out[m]["enu"][i, :, 0], out[m]["enu"][i, :, 1])
            print(doy, i, f"{m:22s} {time.time() - tt:5.1f}s fix {f.mean():.2f} h_end {np.nanmean(h[-20:]) * 100:6.1f} cm", flush=True)
    S.RESULTS.mkdir(exist_ok=True)
    np.savez_compressed(
        S.RESULTS / f"epochs_{doy}_{group}.npz",
        methods=np.array(methods),
        session_start=np.array([str(a) for a, _ in sess]),
        **{f"{m}|{k}": v for m in methods for k, v in out[m].items()},
    )


if __name__ == "__main__":
    # python run_solutions.py <group> [doy ...]
    group = sys.argv[1]
    for a in sys.argv[2:] or S.DOYS:
        main(int(a), group)
