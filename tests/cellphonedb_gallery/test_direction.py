"""Check all arrow links against the native author result tables independently."""
import sys
from pathlib import Path
import pandas as pd
from pandas.testing import assert_frame_equal
m=pd.read_csv(sys.argv[1],sep="\t").set_index("id_cp_interaction")
e=pd.read_csv(sys.argv[2],sep="\t").set_index("id_cp_interaction")
out=Path(sys.argv[3])
expected=[]
for id,row in e.iterrows():
    if row.directionality!="Ligand-Receptor": continue
    for pair,v in row.items():
        if pair.count("|")!=1 or v!=1: continue
        mean=m.loc[id,pair]
        if pd.isna(mean) or mean<=0: continue
        source,target=pair.split("|")
        expected.append([id,row.interacting_pair,row.partner_a,row.partner_b,source,target,mean,v])
expected=pd.DataFrame(expected,columns=["id","interaction","ligand","receptor","source","target","mean","evidence"])
got=pd.read_csv(out/"direction_source.csv")
keys=["id","source","target"]
assert_frame_equal(got.sort_values(keys).reset_index(drop=True),expected.sort_values(keys).reset_index(drop=True),check_dtype=False)
counts=expected.groupby(["source","target"]).size().rename("value").reset_index().sort_values(["value","source","target"],ascending=[False,True,True]).head(20)
assert_frame_equal(pd.read_csv(out/"H03_links.csv").reset_index(drop=True),counts.reset_index(drop=True),check_dtype=False)
focus=pd.read_csv(out/"H04_links.csv")
assert focus.id.nunique()==1
exp=expected[expected.id==focus.id.iloc[0]].sort_values(["mean","source","target"],ascending=[False,True,True]).head(20)
assert_frame_equal(focus.reset_index(drop=True),exp.reset_index(drop=True),check_dtype=False)
assert len(list(out.glob("H*.pdf")))==2 and len(list(out.glob("H*.png")))==2
print(f"Verified {len(got)} native directed interactions across cell pairs; both link tables agree.")
