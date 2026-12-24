"""CI: independent numeric assertions on actual CellPhoneDB output."""
import sys
from pathlib import Path
import json
import pandas as pd
import numpy as np

means,pvals,out = map(Path,sys.argv[1:4])
manifest=json.loads((out/"manifest.json").read_text())
m=pd.read_csv(means,sep="\t").set_index("id_cp_interaction")
p=pd.read_csv(pvals,sep="\t").set_index("id_cp_interaction").loc[m.index]
cols=[c for c in m if "|" in c]
assert len(m)==837 and len(cols)==144
counts=((p[cols]<.05)&(m[cols]>0)).sum()
actual=pd.read_csv(out/"pair_summary.csv").set_index("cell_pair")
assert np.array_equal(actual.loc[cols,"n_significant"],counts)
assert actual.n_available.eq(len(m)).all()
f=manifest["focus_pair"]
assert f==counts.idxmax()
source=pd.read_csv(out/"focus_pair_source.csv").set_index("id_cp_interaction")
assert np.allclose(source.loc[m.index,"mean"],m[f])
assert np.allclose(source.loc[m.index,"pvalue"],p[f])
assert manifest["n_interactions"]==837 and manifest["n_pair_columns"]==144
assert len(list(out.glob("C*.pdf")))==len(list(out.glob("C*.png")))==7
print("Real public output: 837 interactions, 144 combinations, seven plots, exact counts and focus values verified.")
