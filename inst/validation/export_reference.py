"""
Reference values from the paper's Python engine (jp_engine.py) for validating djoinpoint.
Run from the paper's project directory:
    cd ~/Downloads/distributional-joinpoint && python3 ~/djoinpoint/inst/validation/export_reference.py
Writes ~/djoinpoint/inst/validation/reference.json: for each series and rho in {0, 0.45},
the minimum residual sum of squares and best joinpoint set for k = 0..3, and at the paper's
selected joinpoints the APC/AAPC estimates, parametric intervals and dispersion.
"""
import json, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.getcwd())
from jp_engine import Joinpoint

A = pd.read_csv("brfss_deheaped_agestd.csv").sort_values("year")
C = pd.read_csv("brfss_deheaped.csv").sort_values("year")
N = pd.read_csv("natality_features.csv"); N = N[N.version == "singletons"].sort_values("year")
BR, BW = [[1995, 2024], [2015, 2024]], [[1985, 2025], [2016, 2025]]
series = [
    ("brfss_std_median", A.year, A.dh_log_p50, A.se_dh_log_p50, 2011, [2005], BR),
    ("brfss_std_upper", A.year, A.dh_upper, A.se_dh_upper, 2011, [2003], BR),
    ("brfss_std_lower", A.year, A.dh_lower, A.se_dh_lower, 2011, [], BR),
    ("brfss_crude_median", C.year, C.dh_log_p50, C.se_dh_log_p50, 2011, [2001, 2009], BR),
    ("bw_median", N.year, N.log_p50, N.se_log_p50, None, [2000, 2007, 2014], BW),
    ("bw_lower", N.year, N.lower, N.se_lower, None, [1994, 2013, 2021], BW),
    ("bw_upper", N.year, N.upper, N.se_upper, None, [2004, 2007], BW),
]
out = []
for name, t, y, se, step, knots, ranges in series:
    t, y, se = (np.asarray(v, float) for v in (t, y, se))
    rec = dict(name=name, period=t.tolist(), y=y.tolist(), se=se.tolist(), step=step, knots=knots,
               ranges=ranges, rho={})
    for rho in (0.0, 0.45):
        jp = Joinpoint(t, se, rho=rho, step_at=step)
        best = {}
        for k in range(4):
            s, ks = jp.best(y, k)
            best[str(k)] = dict(sse=float(s), knots=[float(v) for v in ks])
        inf = jp.inference(y, tuple(knots), [tuple(r) for r in ranges], 2, np.random.default_rng(0))
        rows = [dict(term=r["term"], est=r["est"], lo=r["ci_param"][0], hi=r["ci_param"][1]) for r in inf["rows"]]
        rec["rho"][str(rho)] = dict(best=best, rows=rows, phi=inf["phi"], df=inf["df"])
    out.append(rec)
json.dump(out, open(os.path.expanduser("~/djoinpoint/inst/validation/reference.json"), "w"), indent=1)
print("wrote", len(out), "series")
