"""Independently verify values, unknowns, selected complete-case denominators."""
import sys
from pathlib import Path
import json
import pandas as pd
import numpy as np

mf=Path(sys.argv[1]);out=Path(sys.argv[2])
a=json.loads((out/"comparison_manifest.json").read_text())
manifest=pd.read_csv(mf)
source=pd.read_csv(out/"comparison_source.csv")
for r in manifest.itertuples():
    m=pd.read_csv(mf.parent/r.means,sep=None,engine="python").set_index("id_cp_interaction")
    e=pd.read_csv(mf.parent/r.evidence,sep=None,engine="python").set_index("id_cp_interaction")
    s=source[source.group==r.group]
    for x in s.itertuples():
        v=m.loc[x.interaction_id,x.cell_pair]
        ev=e.loc[x.interaction_id,x.cell_pair] if x.interaction_id in e.index and x.cell_pair in e else np.nan
        assert np.isclose(v,x.mean,equal_nan=True) and np.isclose(ev,x.evidence,equal_nan=True)
        hit=v>0 and (ev<a["alpha"] if a["mode"]=="statistical" else ev==1)
        expected="unknown" if pd.isna(ev) or pd.isna(v) else ("qualified" if hit else "not qualified")
        assert x.status==expected
c=pd.read_csv(out/"matched_count_source.csv")
for r in c.itertuples():
    s=source[source.cell_pair==r.cell_pair].pivot(index="interaction_id",columns="group",values="status")
    valid=s.ne("unknown").all(axis=1)
    assert r.common_available==valid.sum() and r.qualified==(s.loc[valid,r.group]=="qualified").sum()
assert len(list(out.glob("M*.pdf")))==len(list(out.glob("M*.png")))==6
print("Verified",len(source),"selected group/interaction/pair entries; complete-case count denominators correct.")
