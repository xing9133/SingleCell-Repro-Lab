"""Independent numeric test of the rendered selection, including DEG vs statistical semantics."""
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd

means,evidence,out = map(Path,sys.argv[1:4])
a=json.loads((out/"dot_manifest.json").read_text())
m=pd.read_csv(means,sep=None,engine="python").set_index("id_cp_interaction")
e=pd.read_csv(evidence,sep=None,engine="python").set_index("id_cp_interaction")
source=pd.read_csv(out/"dot_source.csv")
assert len(source)==len(a["ids"])*len(a["pairs"])
for row in source.itertuples():
    v=m.loc[row.interaction_id,row.cell_pair]
    p=e.loc[row.interaction_id,row.cell_pair]
    assert np.isclose(v,row.mean,equal_nan=True)
    assert np.isclose(p,row.evidence,equal_nan=True)
    expected=(p<a["alpha"] if a["mode"]=="statistical" else p==1) and v>0
    assert bool(row.qualifies)==expected
    assert bool(row.available)==(pd.notna(v) and pd.notna(p))
z=pd.read_csv(out/"row_scaled_mean.csv",index_col=0)
sel=m.loc[a["ids"],a["pairs"]]
expected=sel.sub(sel.min(axis=1),axis=0).div((sel.max(axis=1)-sel.min(axis=1)).replace(0,np.nan),axis=0)
assert np.allclose(expected,z,equal_nan=True)
for stem in a["plots"]:
    assert (out/(stem+".pdf")).stat().st_size>1000
    assert (out/(stem+".png")).stat().st_size>1000
assert len(a["plots"])>=4
if "D07_v5_score" in a["plots"]:
    score=pd.read_csv(sys.argv[4],sep=None,engine="python").set_index("id_cp_interaction")
    actual=pd.read_csv(out/"interaction_score_source.csv",index_col=0)
    assert np.allclose(score.loc[a["ids"],a["pairs"]],actual,equal_nan=True)
print(a["mode"], "validated",len(a["plots"]),"standalone figures and",len(source),"source cells")
