# For validation only: derive UMAP in regulon activity space, never label as RNA UMAP.
import pandas as pd
import umap
auc = pd.read_csv("data/auc.csv", index_col="cell_id")
meta = pd.read_csv("data/meta.csv", index_col="cell_id").loc[auc.index]
meta[["x","y"]] = umap.UMAP(n_neighbors=15, min_dist=.3, random_state=42, n_jobs=1).fit_transform(auc)
meta.to_csv("data/meta_embedding.csv")
