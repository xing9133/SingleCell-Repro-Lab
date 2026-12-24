"""Independent synthetic fixture, not scientific evidence."""
import numpy as np
import pandas as pd
from pathlib import Path
import subprocess,sys,tempfile,shutil
script=Path(__file__).with_name("pathway_gallery.py")
if not script.exists(): script=Path(__file__).resolve().parents[2]/"gallery/PathwayScores/pathway_gallery.py"
with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp); rng=np.random.default_rng(27); ids=[f"cell{i}" for i in range(120)]
    paths=["Glycolysis","Cholesterol homeostasis","Oxidative phosphorylation","Constant score"]
    s=pd.DataFrame(rng.normal(size=(120,4)),columns=paths); s[paths[-1]]=0.0
    s.insert(0,"cell_id",ids); s.to_csv(p/"scores.csv",index=False)
    m=pd.DataFrame({"cell_id":ids,"celltype":np.tile(["Microglia","Astrocyte","Neuron"],40),
                    "sample":np.repeat(["S1","S2","S3","S4"],30),
                    "condition":np.repeat(["Control","Control","Model","Model"],30),
                    "x":rng.normal(size=120),"y":rng.normal(size=120)})
    m.sample(frac=1,random_state=4).to_csv(p/"meta.csv",index=False)
    out=p/"out"
    cmd=[sys.executable,str(script),"--scores",str(p/"scores.csv"),"--metadata",str(p/"meta.csv"),
         "--out",str(out),"--method","Synthetic signed score","--focus","Microglia",
         "--reference","Control","--comparison","Model","--label","SYNTHETIC — NOT BIOLOGICAL RESULTS"]
    subprocess.run(cmd,check=True)
    assert len(list(out.glob("M*.pdf")))==7 and len(list(out.glob("M*.png")))==7
    a=s.set_index("cell_id"); meta=m.set_index("cell_id")
    mean=pd.read_csv(out/"celltype_mean_scores.csv",index_col=0)
    assert np.allclose(mean,a.groupby(meta.celltype).mean().T)
    frac=pd.read_csv(out/"fraction_above_threshold.csv",index_col=0)
    assert np.allclose(frac,a.gt(a.median()).groupby(meta.celltype).mean().T)
    sr=pd.read_csv(out/"pathway_spearman.csv",index_col=0)
    assert paths[-1] not in sr.columns and np.allclose(sr,a[paths[:-1]].corr(method="spearman"))
    sample=pd.read_csv(out/"sample_mean_scores.csv")
    expected=pd.concat([meta[["sample","condition","celltype"]],a],axis=1).groupby(["sample","condition","celltype"])[paths].mean()
    assert np.allclose(sample.set_index(["sample","condition","celltype"])[paths],expected)
    delta=pd.read_csv(out/"sample_mean_delta.csv",index_col=0)
    assert np.isclose(delta.loc["Glycolysis","Microglia"],sample.loc[(sample.condition=="Model")&(sample.celltype=="Microglia"),"Glycolysis"].mean()-sample.loc[(sample.condition=="Control")&(sample.celltype=="Microglia"),"Glycolysis"].mean())
    assert len(sample)==12
    if len(sys.argv)>1: shutil.copytree(out,sys.argv[1])
    print("PASS 7 outputs: ID alignment, actual means, above-median fractions, constant scores, Spearman, sample delta")
