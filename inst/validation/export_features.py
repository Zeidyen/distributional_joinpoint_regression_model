"""
Reference features from the paper's code (deheap_brfss.quantile_block) on raw BRFSS BMI, for
validating djoinpoint::dj_features().  Run from the paper's project directory:
    python3 -I ~/djoinpoint/inst/validation/export_features.py data/brfss_v3/brfss_{1995,2010,2024}.csv.gz
"""
import json, os, sys
import numpy as np
import pandas as pd
files = sys.argv[1:]
sys.path.insert(0, os.getcwd())
sys.argv = ["deheap_brfss.py"] + files
import deheap_brfss as D
L = np.array([[0, 1, 0, 0], [0, -1, 0, 1], [-1, 1, 0, 0]], float)   # median, upper (p99/p50), lower (p50/p10)
out = []
for f in files:
    df = pd.read_csv(f)
    df = df[(df.state <= 56) & df.bmi.between(12, 100, inclusive="left")]
    y, w = df.bmi.to_numpy(float), df.weight.to_numpy(float)
    h = df.stratum.astype(str).to_numpy()
    c = (df.state.astype(str) + ":" + df.psu.astype(str)).to_numpy()
    q, V = D.quantile_block(y, w, w.sum(), h, c)
    out.append(dict(file=os.path.basename(f), year=int(df.year.iloc[0]), n=len(df),
                    est=(L @ q).tolist(), cov=(L @ V @ L.T).tolist()))
json.dump(out, open(os.path.expanduser("~/djoinpoint/inst/validation/reference_features.json"), "w"), indent=1)
print("wrote", len(out), "years")
