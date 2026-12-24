import sys
from pathlib import Path
import numpy as np
import pandas as pd

m=pd.read_csv(sys.argv[1],sep=None,engine="python").set_index("id_cp_interaction")
s=pd.read_csv(sys.argv[2],sep=None,engine="python").set_index("id_cp_interaction")
out=Path(sys.argv[3]);t=pd.read_csv(out/"cellsign_source.csv")
for r in t.itertuples():
    assert np.isclose(r.mean,m.loc[r.interaction_id,r.cell_pair],equal_nan=True)
    assert np.isclose(r.cellsign,s.loc[r.interaction_id,r.cell_pair],equal_nan=True)
c=pd.read_csv(out/"cellsign_counts.csv").set_index("Unnamed: 0")
for pair,g in t.groupby("cell_pair"):
    assert c.loc[pair,"flagged"]==g.cellsign.eq(1).sum()
    assert c.loc[pair,"reported"]==g.cellsign.notna().sum()
assert len(list(out.glob("S*.pdf")))==len(list(out.glob("S*.png")))==4
print("Verified",len(t),"native flag/mean values; 4 figures.")
