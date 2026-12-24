# Stage 3.11 | 代谢 / 通路活性评分绘图

[独立 Python 脚本](pathway_gallery.py) 直接读真实已有评分，一次只画一种评分方法，避免把 UCell/AUCell/GSVA 的数值混为同一尺度，不重新运行 SCENIC、scMetabolism 或其它推断。支持 signed scores（如 GSVA），不把负分数当错误。

## 本地使用

1. 已有 Seurat 对象、AUCell 结果、GSVA 矩阵时，可在原 R 环境修改 [export_pathway_scores.R](export_pathway_scores.R) 中的参数，选择 scMetabolism 的 METABOLISM$score、UCell/AddModuleScore 的已存 metadata、AUCell getAUC、或 GSVA 已有矩阵。后者必须为真实细胞级分数，不能将 bulk 样本分数复制到每个细胞。原生 Seurat 对象适配尚待运行验证；不升级或安装包。
2. 已有 CSV 直接使用，Python 需要 numpy、pandas、matplotlib、scipy（Spearman）。例如：

```bash
python pathway_gallery.py --scores pathway_tables/scores.csv --metadata pathway_tables/metadata.csv --out pathway_figures --method "UCell" --pathways "Glycolysis" "Cholesterol homeostasis" --focus Microglia --reference Control --comparison Disease
```

示例 pathway 名称须替换成自己的实际列名；无真实分组时不要设置 condition 或臆造样本。--pathways 未设置时使用前12列，不按显著性自动筛选。--label 可记录数据来源。新输出目录须为空。

| 输入 | 格式 |
|---|---|
| scores.csv | cell_id + 每个通路列；原始评分、有限数值，允许负值 |
| metadata.csv | cell_id, celltype；可选 x,y、sample,condition、donor |
| thresholds.csv（可选） | pathway,threshold，每条通路唯一、指定时需覆盖所有展示通路 |

每个 sample 必须是独立生物样本/供体条件单位，不能是细胞或技术复孔；如提供 donor，同一 donor-condition 的技术重复须先合理汇总。成对设计的组间差图仅描述性展示，不是配对统计检验。所有细胞 ID 严格匹配；缺少可选输入则跳过对应图。

| 图形 | 编码 |
|---|---|
| M01 活性热图 | 每 celltype 平均原始评分再按通路计算 z，色标 ±2，常数灰；保存原始均值 |
| M02 活性点阵 | 颜色为上述 z；面积为分数严格大于每条通路阈值的细胞比例；默认数据集全体细胞中位数，非阳性/激活判定，零比例不画点 |
| M03 活性 UMAP | 已有坐标，每条通路独立原始色阶，不能跨图按颜色比较绝对分数 |
| M04 细胞层分布 | 小提琴和中位数，常数/单细胞用点；无细胞伪重复 p 值 |
| M05 样本层活性对比 | 指定 celltype，每样本一个均值点和组均值，显示真实 n，无检验 |
| M06 样本层差值热图 | 指定比较减参考条件；各组对样本均值等权，至少2个样本/组；缺失灰色 |
| M07 通路相关性 | 细胞层 Spearman rho，排除常量，不代表因果或独立样本推断 |

## 公开参考及验收

- [scMetabolism 官方仓库及固定源码](https://github.com/wu-yc/scMetabolism/tree/59d6d2b35482013a0ad8bc4db9d588aa8bb37b75)：检查 compute_metabolism_Seurat.R、visualize_metabolism.R、METABOLISM$score 接口；其原生函数并未执行。
- [UCell 固定源码](https://github.com/carmonalab/UCell/tree/29e04a9c06a4c2bbc0981599a8a6e71a312607cd)，[Bioconductor UCell](https://bioconductor.org/packages/UCell/)、[AUCell](https://bioconductor.org/packages/AUCell/)、[GSVA](https://bioconductor.org/packages/GSVA/)；图形独立实现，非原论文复制。
- 独立人工测试：7 类 PDF/PNG、ID 对齐、分组均值、阈值比例、常数通路、相关性、样本差值均已实跑验证，不能作为生物学证据。
- 真实测试（[CI 51580608349](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51580608349) 已通过，[测试图形](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51580608349/artifacts/17765277613) 已下载核查）：Scanpy 官方 PBMC3k raw counts 与 processed UMAP/注释严格匹配，scMetabolism 固定 KEGG GMT 预先选定6条代谢通路；原生 UCell、AUCell 全部2638细胞、32738基因及 GSVA 原生算法的固定分层352细胞子集分别计算，5类图形分别执行，共15张实际图。不再分发 GMT 或逐细胞源表，仅共享图形和汇总源数据。原数据 accession/再分发许可尚未独立核实，使用官方公开下载来源，不提交原始文件。单个 PBMC 数据没有真实疾病/供体条件，M05–M06 仍仅独立人工测试。不同算法及不同细胞数的原始分数禁止直接合并对比。
