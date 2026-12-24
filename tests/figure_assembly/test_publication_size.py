"""Independent synthetic checks; not biological evidence."""
import sys
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(42)
groups = ["B cells", "CD4 T cells", "CD8 T cells", "CD14+ Monocytes",
          "FCGR3A+ Monocytes", "Dendritic cells", "NK cells", "Megakaryocytes"]
paths = ["Glycolysis / Gluconeogenesis", "Citrate cycle (TCA cycle)",
         "Pentose phosphate pathway", "Oxidative phosphorylation",
         "Fatty acid degradation", "Steroid biosynthesis"]
n = 240
idx = np.arange(n) % len(groups)
values = rng.normal(size=(n,6))
values[:,0] = 0.5  # constant scores: z/correlation NA, fraction zero
cells = [f"synthetic_{i}" for i in range(n)]
scores = pd.DataFrame(values, columns=paths)
scores["cell_id"] = cells
meta = pd.DataFrame({"cell_id":cells,"celltype":np.array(groups)[idx],
                     "x":rng.normal(size=n), "y":rng.normal(size=n)})
scores.to_csv(out/"scores.csv", index=False)
meta.sample(frac=1,random_state=1).to_csv(out/"meta.csv",index=False)
base = Path(__file__).resolve().parents[2]/"gallery/FigureAssembly"
if not base.exists():
    base = Path(__file__).resolve().parent
render = [sys.executable,str(base/"render_pathway_figure.py"),
          "--scores",str(out/"scores.csv"),"--metadata",str(out/"meta.csv"),
          "--out",str(out/"render"),"--method","Synthetic score",
          "--label","SYNTHETIC layout fixture"]
subprocess.run(render,check=True)
subprocess.run([sys.executable,str(base/"audit_figure_pdf.py"),
                str(out/"render/Figure_Combined.pdf"),"--out",str(out/"render/audit.json")],check=True)
z = pd.read_csv(out/"render/celltype_mean_z.csv",index_col=0)
fraction = pd.read_csv(out/"render/fraction_above_median.csv",index_col=0)
means = pd.read_csv(out/"render/celltype_mean_scores.csv",index_col=0)
corr = pd.read_csv(out/"render/pathway_spearman.csv",index_col=0)
assert z.iloc[0].isna().all() and corr.iloc[0].isna().all()
assert (fraction.iloc[0]==0).all()
for g in groups:
    assert np.allclose(means[g], values[idx==groups.index(g)].mean(axis=0))
    assert np.allclose(fraction[g], (values[idx==groups.index(g)]>np.median(values,axis=0)).mean(axis=0))
assert np.allclose(z.iloc[1:].mean(axis=1),0)
# Missing cell must fail rather than silently intersect.
meta.iloc[:-1].to_csv(out/"meta.csv",index=False)
assert subprocess.run(render,capture_output=True).returncode != 0
print("Synthetic checks passed: ID join, numeric results, constant scores, PDF size/typography, missing ID refusal.")
