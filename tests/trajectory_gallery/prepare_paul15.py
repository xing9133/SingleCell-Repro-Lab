"""CI only: infer DPT + PAGA on genuine published Paul15 data.
The R gallery never calls this script, and does not infer a trajectory.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc

Path("data").mkdir(exist_ok=True)
sc.settings.datasetdir = Path("data/scanpy")
sc.settings.datasetdir.mkdir(parents=True, exist_ok=True)
adata = sc.datasets.paul15()
assert adata.obs_names.is_unique and adata.var_names.is_unique
root = int(adata.uns["iroot"])  # provided by Scanpy dataset, not selected from outcome
assert 0 <= root < adata.n_obs
root_id = str(adata.obs_names[root])
# Paul15 loader provides debatched expression. Use log1p as in Scanpy example.
assert np.min(adata.X) >= 0
sc.pp.log1p(adata)
sc.pp.pca(adata, n_comps=30, random_state=42)
sc.pp.neighbors(adata, n_neighbors=20, n_pcs=30, random_state=42)
sc.tl.diffmap(adata, n_comps=15, random_state=42)
sc.tl.dpt(adata, n_dcs=10)
sc.tl.umap(adata, random_state=42)
sc.tl.paga(adata, groups="paul15_clusters")
xy = adata.obsm["X_umap"]
m = pd.DataFrame({
    "cell_id": adata.obs_names.astype(str),
    "celltype": adata.obs["paul15_clusters"].astype(str).to_numpy(),
    "pseudotime": adata.obs["dpt_pseudotime"].to_numpy(),
    "x": xy[:, 0],
    "y": xy[:, 1],
})
assert np.isfinite(m.pseudotime).sum() > 100
m.to_csv("data/trajectory_cells.csv", index=False)
# PAGA is a cluster abstraction, not a Monocle principal graph.
# Draw significant stored connectivity at cluster centroids in this UMAP.
groups = list(adata.obs["paul15_clusters"].cat.categories)
pos = m.groupby("celltype", observed=True)[["x", "y"]].mean()
adj = adata.uns["paga"]["connectivities"].tocoo()
edges = []
for i, j, w in zip(adj.row, adj.col, adj.data):
    if i < j and w >= 0.1:
        s, t = groups[i], groups[j]
        edges.append({"source": s, "target": t, "x": pos.loc[s, "x"],
                      "y": pos.loc[s, "y"], "xend": pos.loc[t, "x"],
                      "yend": pos.loc[t, "y"], "PAGA_connectivity": w})
assert edges
pd.DataFrame(edges).to_csv("data/paga_edges.csv", index=False)
# Predeclared genes, not chosen to match visual trend.
genes = [g for g in ["Gata1", "Mpo", "Elane", "Cebpa", "Car1", "Gata2"] if g in adata.var_names][:4]
assert len(genes) >= 3
values = adata[:, genes].X
if hasattr(values, "toarray"):
    values = values.toarray()
expr = pd.DataFrame(values, columns=genes)
expr.insert(0, "cell_id", adata.obs_names.astype(str))
expr.to_csv("data/trajectory_expression.csv", index=False)
Path("data/trajectory_provenance.txt").write_text(
    f"Paul et al. 2015; scanpy.datasets.paul15(); scanpy {sc.__version__}\n"
    f"Provided root index {root}, cell {root_id}, label {m.celltype.iloc[root]}\n"
    "log1p supplied debatched expression, PCA 30, neighbors 20, diffusion 15, DPT 10; seed 42.\n"
    "PAGA connectivity >=0.1 at UMAP cluster centroids: abstract group graph, not physical trajectory.\n"
    "Different dataset from CytoTRACE2 official pancreas prediction table.\n"
)
