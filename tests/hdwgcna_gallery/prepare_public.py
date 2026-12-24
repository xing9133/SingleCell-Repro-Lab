"""CI only: genuine Paul15 public single-cell expression, not native hdWGCNA."""
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
Path("data").mkdir(exist_ok=True)
sc.settings.datasetdir=Path("data/scanpy")
adata=sc.datasets.paul15()
assert adata.obs_names.is_unique and adata.var_names.is_unique
assert np.min(adata.X)>=0
sc.pp.log1p(adata)
sc.pp.pca(adata,n_comps=30,random_state=42)
sc.pp.neighbors(adata,n_neighbors=20,n_pcs=30,random_state=42)
sc.tl.umap(adata,random_state=42)
# Predeclared 400 highest variance genes for small conventional WGCNA CI only.
x=adata.X.toarray() if hasattr(adata.X,"toarray") else np.asarray(adata.X)
order=np.argsort(-x.var(axis=0),kind="stable")[:400]
pd.DataFrame(x[:,order],index=adata.obs_names,columns=adata.var_names[order]).to_csv("data/paul15_expression.csv",index_label="cell_id")
xy=adata.obsm["X_umap"]
pd.DataFrame({"cell_id":adata.obs_names,"celltype":adata.obs["paul15_clusters"].astype(str),"x":xy[:,0],"y":xy[:,1]}).to_csv("data/paul15_metadata.csv",index=False)
