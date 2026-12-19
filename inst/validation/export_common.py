"""
Reference values from the paper's Python engine for validating dj_common_test() and
dj_compare_groups().  Run from the paper's project directory:
    cd ~/Downloads/distributional-joinpoint && python3 ~/djoinpoint/inst/validation/export_common.py
Writes ~/djoinpoint/inst/validation/reference_common.json with
  common: for each common-joinpoint test of the paper's applications (ar_inference.cases()) and
          rho in {0, 0.45}, the statistic C, the separate and restricted joinpoint sets, and the
          paper's p-value (9,999 permutations, common_primary.csv);
  gaps:   for each pair of BRFSS groups and feature, the gap trend with its parametric interval at
          rho = 0.45 and the paper's parallelism p-value (1,999 permutations, gaps_ar.csv).
The statistic and restricted fit are computed exactly as in jp_engine.coincidence_multi_p.
"""
import json, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.getcwd())
from jp_engine import Joinpoint, _membership, STEP_YEAR
from ar_inference import cases, RHO


def common_obs(jp1, y1, k1, jp2, y2, k2):
    """The deterministic part of coincidence_multi_p: statistic, separate and restricted sets."""
    s1, s2 = jp1._sse(y1, k1), jp2._sse(y2, k2)
    ph1 = s1.min() / (jp1.T - jp1.npar0 - 2 * k1)
    ph2 = s2.min() / (jp2.T - jp2.npar0 - 2 * k2)
    pairs = [(j, a, b) for j, (a, b) in enumerate(zip(_membership(jp1, k1), _membership(jp2, k2)))
             if len(a) and len(b)]
    sep = s1.min() / ph1 + s2.min() / ph2
    com = min(s1[i].min() / ph1 + s2[m].min() / ph2 for _, i, m in pairs)
    j, i, m = min(pairs, key=lambda q: s1[q[1]].min() / ph1 + s2[q[2]].min() / ph2)
    return dict(C=float((com - sep) / sep),
                separate=[list(jp1.sets[k1][int(np.argmin(s1))]), list(jp2.sets[k2][int(np.argmin(s2))])],
                shared=float(jp1.cands[j]),
                restricted=[list(jp1.sets[k1][i[np.argmin(s1[i])]]), list(jp2.sets[k2][m[np.argmin(s2[m])]])])


P = pd.read_csv("common_primary.csv").set_index("tag")
common = []
for tag, (t, y1, s1), k1, (_, y2, s2), k2, step in cases():
    rec = dict(tag=tag, period=list(map(float, t)), y1=list(map(float, y1)), se1=list(map(float, s1)), k1=k1,
               y2=list(map(float, y2)), se2=list(map(float, s2)), k2=k2, step=step, rho={})
    for rho, col in ((RHO, "p_ar"), (0.0, "p_ind")):
        r = common_obs(Joinpoint(t, s1, rho=rho, step_at=step), y1, k1, Joinpoint(t, s2, rho=rho, step_at=step), y2, k2)
        r["p"] = float(P.loc[tag, col])
        rec["rho"][f"{rho:g}"] = r
    common.append(rec)

G = pd.read_csv("brfss_deheaped_groups.csv")
GA = pd.read_csv("gaps_ar.csv")
cols = {"median": ("dh_log_p50", "se_dh_log_p50"), "p99 / median": ("dh_upper", "se_dh_upper"),
        "median / p10": ("dh_lower", "se_dh_lower")}
gaps = []
for r in GA.itertuples():
    a, b = r.pair.split(" vs ")
    A = G[G.group == a].sort_values("year")
    B = G[G.group == b].sort_values("year")
    y, se = cols[r.feature]
    gaps.append(dict(pair=r.pair, feature=r.feature, period=list(map(float, A.year)),
                     ya=list(map(float, A[y])), sa=list(map(float, A[se])), yb=list(map(float, B[y])),
                     sb=list(map(float, B[se])), step=STEP_YEAR, rho=RHO, trend=r.trend, lo=r.lo, hi=r.hi,
                     parallel_p=r.parallel_p))

out = os.path.expanduser("~/djoinpoint/inst/validation/reference_common.json")
json.dump(dict(common=common, gaps=gaps), open(out, "w"))
print(f"wrote {out}: {len(common)} common-joinpoint cases, {len(gaps)} gaps")
