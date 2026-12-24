"""Synthetic schema and numerical smoke test only."""
import numpy as np
import pandas as pd
from pathlib import Path
import subprocess, sys, tempfile, shutil
script=Path(__file__).with_name("hdwgcna_gallery.py")
if not script.exists(): script=Path(__file__).resolve().parents[2]/"gallery/hdWGCNA/hdwgcna_gallery.py"
with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp); inp=p/"input"; inp.mkdir()
    rng=np.random.default_rng(42)
    mods=["blue","brown","turquoise"]; genes=[f"G{i}" for i in range(30)]
    m=pd.DataFrame({"gene":genes,"module":np.repeat(mods,10),"color":np.repeat(mods,10),"kME":rng.uniform(-.3,.99,30)})
    m.to_csv(inp/"modules.csv",index=False)
    ids=[f"cell{i}" for i in range(60)]
    me=pd.DataFrame(rng.normal(size=(60,3)),columns=mods); me.insert(0,"cell_id",ids); me.to_csv(inp/"eigengenes.csv",index=False)
    meta=pd.DataFrame({"cell_id":ids,"celltype":np.tile(["A","B","C"],20),"x":rng.normal(size=60),"y":rng.normal(size=60),
                       "sample":np.repeat(["S1","S2","S3","S4"],15),"condition":np.repeat(["C","C","D","D"],15)})
    meta.to_csv(inp/"metadata.csv",index=False)
    pd.DataFrame({"power":[1,2,4,6,8],"signed_R2":[.1,.3,.5,.8,.9],"mean_k":[100,70,35,15,4]}).to_csv(inp/"soft_power.csv",index=False)
    import itertools
    pairs=[(a,b,rng.uniform(.01,.8)) for g in mods for a,b in itertools.combinations(m.loc[m.module==g,"gene"],2)]
    pd.DataFrame(pairs,columns=["gene1","gene2","TOM"]).to_csv(inp/"edges.csv",index=False)
    out=p/"out"
    subprocess.run([sys.executable,str(script),"--input",str(inp),"--out",str(out),"--label","SYNTHETIC TEST — NOT BIOLOGICAL RESULTS"],check=True)
    assert len(list(out.glob("W*.pdf")))==7 and len(list(out.glob("W*.png")))==7
    actual=pd.read_csv(out/"ME_correlation_source.csv",index_col=0)
    assert np.allclose(actual,me[mods].corr())
    actual=pd.read_csv(out/"ME_celltype_mean_source.csv",index_col=0)
    assert np.allclose(actual,me[mods].groupby(meta.celltype).mean().T)
    actual=pd.read_csv(out/"hub_genes_source.csv")
    assert set(actual.gene)==set(m.groupby("module").apply(lambda x:x.nlargest(8,"kME"),include_groups=False).gene)
    assert (pd.read_csv(out/"TOM_display_edges.csv").TOM>=.05).all()
    sample=pd.read_csv(out/"ME_sample_mean_source.csv")
    assert len(sample)==12
    if len(sys.argv)>1: shutil.copytree(out,sys.argv[1])
    print("PASS 7 layouts, signed kME, ME correlation, group means, TOM filter, sample means")
