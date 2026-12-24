"""独立人工 fixture：测试 optional 输入、源数据数值和完整导出，不代表生物学发现。"""
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
import pandas as pd
from scipy.spatial.distance import jensenshannon

script = Path(__file__).with_name("scenic_gallery.py")
if not script.exists():
    script = Path(__file__).resolve().parents[2] / "gallery/pySCENIC/scenic_gallery.py"
with tempfile.TemporaryDirectory() as tmp:
    p = Path(tmp)
    rng = np.random.default_rng(24)
    ids = [f"cell{i}" for i in range(96)]
    meta = pd.DataFrame({"cell_id":ids,"celltype":["A","B","C"]*32,
                         "sample":np.repeat(["s1","s2","s3","s4"],24),
                         "condition":np.repeat(["control","control","model","model"],24),
                         "x":rng.normal(size=96),"y":rng.normal(size=96)})
    auc = pd.DataFrame(rng.uniform(.01,.6,(96,6)), columns=[f"TF{i}(+)" for i in range(6)])
    auc.insert(0,"cell_id",ids)
    edges = pd.DataFrame([(r,f"target{i}") for r in auc.columns[1:] for i in range(4)],columns=["regulon","target"])
    auc.to_csv(p/"auc.csv",index=False); meta.to_csv(p/"meta.csv",index=False); edges.to_csv(p/"edges.csv",index=False)
    cmd = [sys.executable,str(script),"--auc",str(p/"auc.csv"),"--metadata",str(p/"meta.csv"),"--edges",str(p/"edges.csv"),"--out",str(p/"out"),"--focus","A","--label","SYNTHETIC FORMAT TEST"]
    subprocess.run(cmd,check=True)
    out=p/"out"
    assert len(list(out.glob("S*.pdf")))==7 and len(list(out.glob("S*.png")))==7
    a=auc.set_index("cell_id"); m=meta.set_index("cell_id")
    rss=pd.read_csv(out/"RSS_all.csv",index_col=0)
    assert np.isclose(rss.loc["A","TF0(+)"],1-jensenshannon(a["TF0(+)"],(m.celltype=="A").astype(int)))
    means=pd.read_csv(out/"celltype_mean_AUC.csv",index_col=0)
    assert np.isclose(means.loc["TF0(+)","A"],a.loc[m.celltype=="A","TF0(+)"].mean())
    s=pd.read_csv(out/"sample_mean_AUC.csv")
    assert np.isclose(s.loc[s["sample"]=="s1","TF0(+)"].iloc[0],a.loc[(m.celltype=="A")&(m["sample"]=="s1"),"TF0(+)"].mean())
    corr=pd.read_csv(out/"AUC_correlations.csv",index_col=0)
    assert np.allclose(corr,corr.T)
    assert np.isclose(corr.loc["TF0(+)","TF1(+)"],a["TF0(+)"].corr(a["TF1(+)"]))
    # Format test only; real loom not available in this fixture.
    try:
        import h5py
    except ImportError:
        print("SKIP loom format test: h5py unavailable")
    else:
        with h5py.File(p/"test.loom","w") as f:
            c=f.create_group("col_attrs"); row=f.create_group("row_attrs")
            c.create_dataset("CellID",data=np.array(ids,dtype="S"))
            names=list(a.columns)
            d=np.empty(len(ids),dtype=[(n,"f8") for n in names])
            for n in names: d[n]=a[n]
            c.create_dataset("RegulonsAUC",data=d)
            row.create_dataset("Gene",data=np.array(["target0","target1"],dtype="S"))
            d=np.ones(2,dtype=[(n,"i1") for n in names]); row.create_dataset("Regulons",data=d)
        sys.path.insert(0,str(script.parent))
        from scenic_gallery import loom_auc
        b,e=loom_auc(p/"test.loom")
        assert np.allclose(b,a) and len(e)==12 and list(b.index)==ids
    if len(sys.argv)>1:
        import shutil
        shutil.copytree(out,sys.argv[1])
    print("PASS 7 layouts; RSS, source AUC, sample mean and correlation checked")
