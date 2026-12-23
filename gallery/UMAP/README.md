# UMAP 01 — 六种布局（U01–U06）

使用已经分析好的 UMAP 坐标；不重新分群、不修改坐标。R/Seurat V4、V5 和 Python/Scanpy 共用一个绘图 CSV。Python 仅载入五列小表，点云栅格化、文字和坐标仍为矢量 PDF；不是整个分析过程的内存优化保证。

| ID | 结构 | 适合 | 公开方法依据 |
|---|---|---|---|
| U01 | 彩色散点 + 外置图例 | 全局细胞群 | [Seurat DimPlot](https://satijalab.org/seurat/reference/dimplot) |
| U02 | 群内标签 + 白色文字描边 | 紧凑型主图 | [Seurat label](https://satijalab.org/seurat/reference/dimplot) |
| U03 | 条件分面，共享轴和色板 | 多时间点、处理组分布 | [scCustomize split plot](https://samuel-marsh.github.io/scCustomize/articles/Gene_Expression_Plotting.html) |
| U04 | 重点群彩色、其余灰色 | 机制相关细胞群定位 | [scCustomize highlight](https://samuel-marsh.github.io/scCustomize/articles/Gene_Expression_Plotting.html) |
| U05 | 每群独立面板、其他群灰底 | 亚群位置关系 | [SCpubr do_DimPlot](https://rdrr.io/cran/SCpubr/man/do_DimPlot.html) |
| U06 | 每群 KDE 相对峰值轮廓 + 点云 | 描述性空间分布 | [ggplot2 density contours](https://ggplot2.tidyverse.org/reference/geom_density_2d.html), [SciPy KDE](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.gaussian_kde.html) |

这是基于公开成熟绘图惯例的**原创 matplotlib 实现**，并非移植上述 R 包源码，也不是某篇高分论文的固定样式或出版验收。U03、U04、U05 是不同展示任务而非新增分析。U06 轮廓为每群 KDE 最大值的20/50/80%，不等同包含20/50/80%细胞，不代表组织绝对密度或真实边界。低于10个细胞/共线群仅绘散点。实际分析图不得将人工分组解释为生物差异。

## 在原 Seurat 环境导出（V4/V5）
```r
# sce 已完成分群和 UMAP，condition 与 celltype 是示例元数据列
u <- Embeddings(sce, "umap")
m <- sce[[]][rownames(u), , drop=FALSE]
d <- data.frame(cell_id=rownames(u), x=u[,1], y=u[,2],
                cluster=m$celltype, group=m$condition)
dir.create("data", showWarnings=FALSE)
write.csv(d, "data/umap.csv", row.names=FALSE)
```
## 在原 Scanpy 环境导出
```python
# adata 已完成分群和 UMAP
from pathlib import Path
import pandas as pd
Path("data").mkdir(exist_ok=True)
d = pd.DataFrame({"cell_id": adata.obs_names,
                  "x": adata.obsm["X_umap"][:, 0],
                  "y": adata.obsm["X_umap"][:, 1],
                  "cluster": adata.obs["celltype"].to_numpy(),
                  "group": adata.obs["condition"].to_numpy()})
d.to_csv("data/umap.csv", index=False)
```
没有实验分组时可将 group 设置为固定字符串（U03 即单面板）；只需绘制 U01/U02 等时可在 IDE 中执行对应章节。不要为绘图造新分组。自定义分群顺序、配色、焦点群、点大小和 DPI 均在脚本顶部，超过20群请扩充色板。长名称、密集标签和众多分面需手动调整尺寸及字号。

安装环境（建议新建独立 Python 环境，不升级原项目）：
```bash
pip install -r gallery/UMAP/requirements.txt
python gallery/UMAP/umap_gallery.py
```
运行前修改脚本顶部的路径、focus（必填真实群名）等参数。

## 实跑验收
2026-12-23：使用 [Case001 V2 公共测试 artifact](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51367044383/artifacts/17677750621) 中 Source_Data/A_C_cells.csv（2,602 个 PBMC3k 真实细胞的既有嵌入、8个聚类、3个人工 condition）。六张 PDF、六张 PNG 已本地生成并人工查看；所有图标记人工 condition，仅用于示范。未执行真实疾病分析，没有声称对任何原文1:1复现。
