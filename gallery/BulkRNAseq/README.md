# Stage 3.14.1 | Bulk RNA-seq 差异表达独立绘图

已有差异分析表直接绘图。**不重新运行差异分析、不修改原始 P/FDR、不自动安装依赖、不自动组图。**

## 使用方法
RStudio 安装 ggplot2、ggrepel 后，按章节运行：

```r
source("bulk_de_gallery.R")
bulk_de_gallery("results.csv", "figures", "DESeq2",
                contrast="Disease vs Control",
                gene_col="gene", alpha=0.05, lfc_cut=1,
                labels=c("ENSG00000123456"))
```
labels 填入实际存在的基因 ID；示例 ID 仅为占位。省略 labels 时各方向按 FDR、|FC|、ID 依序选择最多 8 个基因。输出路径必须为空，避免误用旧图。可调整颜色、阈值、显示截断、标签。输入 CSV 或 TSV。

| 方法 | FC | 原始 P | FDR/调整 P | 丰度 |
|---|---|---|---|---|
| DESeq2 | log2FoldChange | pvalue | padj | baseMean |
| limma | logFC | P.Value | adj.P.Val | AveExpr |
| edgeR | logFC | PValue | FDR | logCPM |

gene 必须是唯一 ID，symbol 可选且允许重复。FC 必须是指定对比的 log2FC；调整 P 必须来自原分析（不假定所有方法的调整策略相同）。丰度可选，缺失时跳过 V05/V06。输入应包含完整测试基因，不能将预先筛选的显著基因表冒充全基因火山图。

## 七种独立图
V01 经典火山图；V02 FC/FDR 分层及标签；V03 指定基因突出显示（未显著也可标记）；V04 连续 FDR 色标；V05 丰度编码气泡火山图；V06 MA 风格图；V07 有符号效应棒棒糖图（不虚构 CI）。各图 PDF、300 dpi PNG、源值 CSV、参数、版本。V07 在没有选中基因时跳过。DESeq2 丰度为 log10(baseMean+1)，limma/edgeR 保持原始 log 丰度尺度，不跨方法直接比较。丰度点大小为相对显示，不表示分子数。

默认 FDR < 0.05 且 |log2FC| >= 1；FDR 缺失/FC 缺失单独列为 Unknown，不以零代替。0 或极小 FDR 仅在图中截断到 -log10(FDR)=50，原始数值保留。所选标签是可视化选择而非独立验证。

## 公开参考与验证
参考 [EnhancedVolcano 官方教程](https://bioconductor.org/packages/release/bioc/vignettes/EnhancedVolcano/inst/doc/EnhancedVolcano.html) 的阈值、指定标签、连续色标等范式及 [DESeq2 官方教程](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) 的 MA 图；独立 ggplot2/ggrepel 实现，不是复制作者源码，也不是复现原论文 Figure。

CI 使用 Bioconductor airway (GSE52778) 8 个样本、4 个配对细胞系，设计 ~cell+dex，统一过滤后分别运行 DESeq2、limma-voom、edgeR QL 产生真实结果，再以独立脚本核验源值、分类、计数及 PDF/PNG 输出。额外人工边界测试不作生物学结论。运行状态见 Actions；在完成测试前不标记通过。用户付费资料不纳入公共仓库。
