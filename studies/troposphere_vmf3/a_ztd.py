"""Experiment A: a priori zenith delays and gradients of each model vs CODE final troposphere."""
import sys, pickle, warnings, numpy as np
import os
RES = os.environ.get("TROPO_RESULTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"))
os.makedirs(RES, exist_ok=True)
from pygnsslab import pipeline
from pygnsslab.download import Downloader
from pygnsslab.io import read_sinex_tro
from pygnsslab.models.vmf3 import read_station_ell
from pygnsslab.models import troposphere as tropo
warnings.simplefilter("ignore")
dl = Downloader(None)
days = sys.argv[1:]
ell = read_station_ell(dl.vmf3_stations())
out = []
for day in days:
    tro = read_sinex_tro(dl.tropo(day))
    models = {k: pipeline.troposphere_model(k, day, dl) for k in ["vmf3", "vmf3-site", "gpt3", "gpt2w", "niell"]}
    el = np.radians([90.0]); 
    for st in tro.stations:
        if st not in ell: continue
        la, lo, h = ell[st]; lat, lon = np.radians(la), np.radians(lo)
        d = tro.data[st]
        for k, t in enumerate(d["epochs"]):
            if np.isnan(d["TROTOT"][k]): continue
            row = dict(day=day, st=st, lat=la, lon=lo, h=h, t=t, ztd=d["TROTOT"][k], gn=d.get("TGNTOT", [np.nan]*len(d["epochs"]))[k], ge=d.get("TGETOT", [np.nan]*len(d["epochs"]))[k])
            for name, m in models.items():
                try:
                    td = tropo.model_delay(m, t, lat, lon, h, el, None)
                    row[name] = td.zhd + td.zwd
                    row[name + "_zhd"] = td.zhd
                except Exception:
                    row[name] = np.nan
            # gradients (total = hydrostatic + wet) [m]
            g = models["vmf3"].gradients(t, lat, lon)
            row["vmf3_gn"], row["vmf3_ge"] = g[0] + g[2], g[1] + g[3]
            me = models["gpt3"].at(t, lat, lon, h)
            row["gpt3_gn"], row["gpt3_ge"] = me.gn_h + me.gn_w, me.ge_h + me.ge_w
            out.append(row)
    print(day, len(out), flush=True)
pickle.dump(out, open(f"{RES}/ztd_{days[0]}_{days[-1]}.pkl", "wb"))
