"""CI only: actual 10x PBMC3k counts and Scanpy public annotated embedding."""
from pathlib import Path
import pandas as pd
import scanpy as sc
from scipy.io import mmwrite
Path("data").mkdir(exist_ok=True)
sc.settings.datasetdir=Path("data/scanpy")
raw=sc.datasets.pbmc3k()
annot=sc.datasets.pbmc3k_processed()
raw.var_names_make_unique()
assert raw.obs_names.is_unique and annot.obs_names.is_unique
assert set(annot.obs_names)<=set(raw.obs_names)
raw=raw[annot.obs_names,:]
mmwrite("data/counts.mtx",raw.X.T)
pd.Series(raw.var_names).to_csv("data/genes.tsv",index=False,header=False)
pd.Series(raw.obs_names).to_csv("data/cells.tsv",index=False,header=False)
xy=annot.obsm["X_umap"]
pd.DataFrame({"cell_id":annot.obs_names,"celltype":annot.obs["louvain"].astype(str).to_numpy(),"x":xy[:,0],"y":xy[:,1]}).to_csv("data/metadata.csv",index=False)
