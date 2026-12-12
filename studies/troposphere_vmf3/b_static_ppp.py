"""Experiment B: static daily PPP (float, COD final, GPS+Galileo) with each troposphere model."""
import sys, os, pickle, time, warnings, numpy as np
RES = os.environ.get("TROPO_RESULTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"))
os.makedirs(RES, exist_ok=True)
from pygnsslab import pipeline
from pygnsslab.download import Downloader
from pygnsslab.io import read_sinex_tro, read_rinex_obs
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.positioning.ppp import PPPConfig
warnings.simplefilter("ignore")
day, stations = sys.argv[1], sys.argv[2].split(",")
MODELS = ["vmf3", "vmf3-site", "gpt3", "gpt2w", "niell"]
dl = Downloader(None)
tro = read_sinex_tro(dl.tropo(day))
models = {k: pipeline.troposphere_model(k, day, dl) for k in MODELS}
out = f"{RES}/pos_{day}_{stations[0]}.pkl"
res = pickle.load(open(out, "rb")) if os.path.exists(out) else {}
for st in stations:
    try:
        obs = read_rinex_obs(dl.obs(st, day)); ref = pipeline.reference_position(st, day, dl)
    except Exception as e:
        print(st, "no data", repr(e)[:100], flush=True); continue
    if ref is None: print(st, "no ref"); continue
    for mask in (3.0, 7.0):
        for k in MODELS:
            key = (st, mask, k)
            if key in res: continue
            cfg = PPPConfig(systems="GE", mode="static", elevation_mask=mask, interval=300.0)
            t = time.time()
            try:
                sol = pipeline.ppp_auto(st, day, config=cfg, downloader=dl, obs=obs, troposphere=models[k], ac="COD", ambiguity_resolution=False)
            except Exception as e:
                print(st, mask, k, "ERROR", repr(e)[:200], flush=True); continue
            xyz = sol.info.get("final_xyz", None)
            if xyz is None:
                if not sol.valid.any():
                    print(st, mask, k, "no valid epoch", flush=True); continue
                xyz = sol.xyz[sol.valid][-1]
            la_, lo_, _ = ecef_to_geodetic(ref); enu = ecef_to_enu(np.asarray(xyz) - ref, float(la_), float(lo_))
            ztd = sol.extra["ztd"]; dz = []
            s4 = st[:4].upper()
            if s4 in tro.data:
                for i, ep in enumerate(sol.epochs):
                    if sol.valid[i] and (ep - ep.astype("datetime64[h]")) == np.timedelta64(0, "ns"):
                        d = tro.data[s4]; j = np.where(d["epochs"] == ep)[0]
                        if j.size: dz.append(ztd[i] - d["TROTOT"][j[0]])
            res[key] = dict(enu=enu, dztd=np.array(dz), info=sol.info.get("troposphere"), runtime=time.time() - t)
            print(day, st, mask, k, np.round(enu * 1000, 1), f"dZTD rms {np.sqrt(np.mean(np.square(dz)))*1000 if dz else np.nan:.1f} mm", f"{time.time()-t:.0f}s", sol.info.get("troposphere"), flush=True)
            pickle.dump(res, open(out, "wb"))
