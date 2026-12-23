# 论文可视化专题库

不重复跑 QC、分群、CellChat 等已经完成的分析。先找目标论文的 Figure/Panel、官方配套源码及数据定义，再使用已有计算结果画图。本目录使用原创示例布局，不声称复现任何特定论文。

## 专题 01 — Marker Atlas
[Marker_Atlas_Figure.R](Marker_Atlas_Figure.R) 是一个 RStudio 可分段运行的中文脚本，输出：
- A 并行双热图，分别表达缩放后群均值与检出率；顶部细胞数量及分群注释。
- B 自定义气泡矩阵，同一坐标中用颜色/面积表达两个变量。
- C UMAP、分群细胞数与气泡矩阵的组合面板。

输入为基础流程已导出的两个 CSV。无需加载 Seurat 或重新分析；适配来自 V4/V5 的同语义表格。如果自己的 RDS 已完成，先在自己的 Seurat 环境导出：

```r
# sce 是已经分析好的对象，genes 由自己指定。
# 先设置正确的 assay 与 Idents(sce)，确认使用了可用于 RNA 表达分析的 data 层；
# V5 若 data 层分裂，需按官方方法 JoinLayers 后再进行 DotPlot。
genes <- c("CD3D", "MS4A1", "LYZ")
p <- DotPlot(sce, features = genes)
write.csv(p$data, "06_marker_dotplot_data.csv", row.names = FALSE)
u <- as.data.frame(Embeddings(sce, "umap"))
u$cell_id <- rownames(u)
u$cluster <- as.character(Idents(sce)[u$cell_id])
write.csv(u, "05_UMAP_coordinates.csv", row.names = FALSE)
```

两表放在同一目录；在脚本最前面修改 input_dir 和 output_dir；手动修改 genes、clusters、色板、点大小、PDF尺寸。已有 CSV 时绘图环境只需要 ggplot2、ComplexHeatmap、circlize、patchwork、scales（及 R 自带 grid）。可在 V4 或 V5 的分析环境外单独安装绘图包，不强制升级 Seurat。
scaled expression 是 Seurat DotPlot 按基因缩放的群均值，不是 logFC 或原始平均 counts；检出率是百分比，非疾病差异的统计证据。请从同一个对象、同一分组定义导出两张表。

方法文档：[ComplexHeatmap](https://jokergoo.github.io/ComplexHeatmap-reference/book/)、[ggplot2](https://ggplot2.tidyverse.org/)、[patchwork](https://patchwork.data-imaginist.com/)、[Seurat DotPlot](https://satijalab.org/seurat/reference/dotplot)。设计为原创通用模板，不宣称这些工具或示例来自某篇指定论文。

验收：独立 GitHub Actions 使用公开 PBMC3k 真实数据生成三张 PDF，验证 source data 及文件输出。[真实 PBMC3k 实跑已通过](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/51359321651)。

## 后续专题（按真实论文 Figure 的优先级添加）
- CellChat: 特定通路跨组配体-受体气泡图、多矩阵比较、弦图；保留原始通信评分含义。
- pySCENIC: regulon AUC 多注释热图、RSS rank、regulon靶基因网络；不把推断当成直接调控证据。
- Monocle2: 拟时序热图、多分支表达趋势及状态组合面板。
- 样本成分图: 各供体比例和组间分布、alluvial（若为真实对应关系）、复杂组合排版。
- 其他：代谢活性、富集、hdWGCNA、转录调控网络等根据文章目标添加。

每个专题优先提交数据定义、可运行脚本、PDF预览、出处及测试记录，不开发通用复杂引擎。原论文逐图复现时需额外核对原始数据、作者代码固定版本和授权。
