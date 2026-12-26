# Stage 3.14.2 | 样本质控与表达热图

RStudio 使用 ggplot2、ggrepel，直接读取已有标准化矩阵，不重算标准化。第一列 gene（唯一 ID），其余列样本；metadata 两列 sample、group，顺序由 metadata 决定，可附 batch（仅保留元数据，不做批次校正）。输入必须是有限数值的适当变换表达量，例如 VST、logCPM 或 log2 表达量，不应直接用 raw counts。

```r
source("bulk_qc_gallery.R")
bulk_qc_gallery("expression.csv","metadata.csv","qc_figures",
                scale_label="DESeq2 VST",top_n=40)
# 可选 genes=c("实际基因ID1","实际基因ID2"), group_order, palette
```

Q01 样本 PCA（标记样本）；Q02 碎石图；Q03 Pearson 相关性热图；Q04 欧氏距离热图；Q05 表达分布箱线图；Q06 完全连接聚类树；Q07 高变或指定基因行 Z-score 热图。每图单独 PDF/300dpi PNG。PCA 使用全部非恒定基因，中心化、不缩放；距离及相关性使用全部输入基因；样本热图共同采用欧氏距离聚类顺序。Q07 不以差异基因筛选代替方差选择，不推断差异显著性。没有自动删除离群样本或批次校正。QC 图仅辅助检查，不能代替测序质量指标。

真实测试使用 airway GSE52778 公开数据、VST 变换和独立数值核对。验证结果以 Actions 为准。参考 DESeq2 官方 vignette 的 sample distances/PCA 部分；这里用 prcomp、hclust 和 ggplot2 实现，不宣称复刻原作者图。
