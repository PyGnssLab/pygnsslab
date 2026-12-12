"""Experiment C: kinematic (forward, epoch-wise position) PPP float with each troposphere model."""
import sys, os, pickle, time, copy, warnings, numpy as np
RES = os.environ.get("TROPO_RESULTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"))
os.makedirs(RES, exist_ok=True)
from pygnsslab import pipeline
from pygnsslab.download import Downloader
from pygnsslab.io import read_rinex_obs
from pygnsslab.coords import ecef_to_enu, ecef_to_geodetic
from pygnsslab.positioning.ppp import PPPConfig
warnings.simplefilter("ignore")
day, stations = sys.argv[1], sys.argv[2].split(",")
dl = Downloader(None)
models = {k: pipeline.troposphere_model(k, day, dl) for k in ["vmf3", "gpt3", "gpt2w", "niell"]}
ng = copy.copy(models["vmf3"]); ng.apply_gradients = False; ng.name = "VMF3 grid, no gradients"
models["vmf3-nograd"] = ng
MASK = float(sys.argv[3]); out = f"{RES}/kin_{day}_{stations[0]}_m{int(MASK)}.pkl"
res = pickle.load(open(out, "rb")) if os.path.exists(out) else {}
for st in stations:
    try:
        obs = read_rinex_obs(dl.obs(st, day)); ref = pipeline.reference_position(st, day, dl)
    except Exception as e:
        print(st, "no data", repr(e)[:100], flush=True); continue
    la, lo, _ = ecef_to_geodetic(ref)
    for k, m in models.items():
        key = (st, MASK, k)
        if key in res: continue
        cfg = PPPConfig(systems="GE", mode="kinematic", elevation_mask=MASK, smoothing=False)
        t = time.time()
        try:
            sol = pipeline.ppp_auto(st, day, config=cfg, downloader=dl, obs=obs, troposphere=m, ac="COD", ambiguity_resolution=False)
        except Exception as e:
            print(st, k, "ERROR", repr(e)[:200], flush=True); continue
        enu = ecef_to_enu(sol.xyz - ref, float(la), float(lo))
        res[key] = dict(enu=enu, valid=sol.valid, epochs=sol.epochs, ztd=sol.extra["ztd"], runtime=time.time() - t)
        ok = sol.valid.copy(); ok[:120] = False
        r = np.sqrt(np.nanmean(enu[ok] ** 2, axis=0)) * 1000
        print(day, st, k, "RMS ENU mm", np.round(r, 1), f"{time.time()-t:.0f}s", flush=True)
        pickle.dump(res, open(out, "wb"))
