"""独立 smoke test：明确人工坐标。检查输出与 source data 保持一致。"""
from pathlib import Path
import os
import subprocess
import sys
import tempfile
import numpy as np
import pandas as pd
from matplotlib.image import imread
from pypdf import PdfReader

script = Path(__file__).resolve().parents[1] / "gallery/UMAP/umap_gallery.py"
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    rng = np.random.default_rng(12)
    n = 90
    cluster = np.repeat(["0","1","rare"], [45,40,5])
    fixture = pd.DataFrame({
        "cell_id": [f"synthetic_{i}" for i in range(n)],
        "x": rng.normal(size=n) + np.repeat([0,4,1], [45,40,5]),
        "y": rng.normal(size=n) + np.repeat([0,1,4], [45,40,5]),
        "cluster": cluster, "group": np.where(np.arange(n)%2, "artificial_A","artificial_B")})
    csv = root/"fixture.csv"
    fixture.to_csv(csv,index=False)
    out = root/"outputs"
    env = dict(os.environ, MPLBACKEND="Agg", UMAP_INPUT=str(csv),
               UMAP_OUTPUT=str(out), UMAP_FOCUS="0", UMAP_TEST_LABEL="SYNTHETIC SMOKE TEST")
    subprocess.run([sys.executable, str(script)],env=env,check=True)
    assert len(list(out.glob("U*.pdf"))) == len(list(out.glob("U*.png"))) == 6
    for pdf in out.glob("U*.pdf"):
        assert len(PdfReader(pdf).pages) == 1
        assert "SYNTHETIC SMOKE TEST" in PdfReader(pdf).pages[0].extract_text()
    for png in out.glob("U*.png"):
        assert imread(png).shape[0] > 400
    pd.testing.assert_frame_equal(pd.read_csv(out/"source_cells.csv",dtype={"cluster":str}),
                                  fixture, check_exact=False)
    status = pd.read_csv(out/"density_status.csv",dtype={"cluster":str})
    assert status.set_index("cluster").loc["rare","status"].startswith("skipped")
    # 拒绝重复 ID，不默默过滤
    bad = pd.concat([fixture,fixture.iloc[[0]]])
    bad.to_csv(csv,index=False)
    proc = subprocess.run([sys.executable,str(script)],env=env,capture_output=True,text=True)
    assert proc.returncode != 0 and "重复细胞 ID" in proc.stderr
print("PASS: six PDF/PNG, test label, source data, rare cluster, invalid input")
