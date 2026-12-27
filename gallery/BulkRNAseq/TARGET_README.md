# Stage 3.14.3 | 目标基因表达与跨队列验证绘图

不重新运行上游分析、不自动做统计检验。使用已有标准化表达值与已有差异模型区间；无配对/无区间时跳过对应图。每张 PDF、300dpi PNG、绘图源数据独立保存。

## 在 RStudio 中运行（只需 ggplot2）

```r
source("bulk_target_gallery.R")
bulk_target_gallery("expression.csv", "target_figures",
                    reference="Control", case="Disease",
                    genes=c("FOSL1","ATP8A1"),
                    effects_csv="effects.csv")
# 无已有模型 CI 时删除 effects_csv 参数。
# 可修改 colors=c("#4575A4","#D6604D"), ncol=2。
```
gene 为数据中的实际且跨队列已确认可对应的 ID；例子仅为用户可替换的目标。建议每次 1–6 个基因，不要将全转录组送入此模块。各队列的样本为独立生物学单位，避免把单细胞当作重复。输出目录须为空。

## CSV 输入格式

expression.csv 必须包含 study,gene,sample,group,expression,scale；可选 subject。
- group 必须是用户明确指定的两个组；编号和方向在各队列相同。其他组先由用户选择；不会自动筛除。
- expression 为已有适当标准化表达值，例如 VST、logCPM 或 TPM（须标明尺度）；同一 study/gene 只能使用一种尺度。不同队列分开显示，不合并样本。
- 同一 study/gene/sample 唯一。subject 为真实配对编号；不配对时留空。提供配对时每个队列/基因/subject 各组必须恰好一条记录，否则拒绝；不按样本顺序猜配对。
- 不作基因 ID 映射，不自动调整批次、协变量或混杂因素。
- effects.csv 可选，字段 study,gene,log2FC,lower,upper,method,contrast,interval。每队列/基因唯一且必须有对应表达记录，区间须包含估计值，contrast 必须为 case vs reference（如 Disease vs Control），interval 必须统一，例如 95% Wald CI。效应及区间均由上游模型提供，不从 TPM/VST 值推算 log2FC，不合并效应，不宣称 Meta 分析。跨队列生物学、模型与实验设计的可比性由研究者核对。

| 图 | 视觉结构 |
|---|---|
| G01 | 箱线+真实样本散点 |
| G02 | 小提琴+散点+中位数；组内 n<3 或恒定值跳过 |
| G03 | 真实配对样本连线 |
| G04 | 个体配对差值（case−reference） |
| G05 | 中位数+四分位间距（不是 CI） |
| G06 | 目标基因热图，队列/基因内 Z-score；恒定值为 NA |
| G07 | 队列效应量及上游模型区间森林图（无合并效应） |

G01–G05 使用每队列/基因独立纵轴及尺度标签。G06 样本轴显示组与样本 ID。输出 plot_manifest.csv 明确列出已生成/跳过的图；group_summary、paired_difference、heatmap_source、effect_source 等均为可核查源表。

## 公开技术来源和验证

参照 [ggplot2 boxplot](https://ggplot2.tidyverse.org/reference/geom_boxplot.html)、[violin](https://ggplot2.tidyverse.org/reference/geom_violin.html)、[DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) 的成熟范式，独立实现。不是照搬已发表图或付费脚本。

CI 使用 GSE52778 airway 的真实 8 个样本、4 个配对细胞系；DESeq2 ~cell+dex 模型产生 log2FC 及未校正的 95% Wald 区间（log2FC ± 1.96×lfcSE），VST 用于表达图。示例基因按同队列 FDR 选取，不能作为独立验证。人工第二队列只验证跨尺度/配对混合输入与图形逻辑；真实独立疾病队列尚待验收。另对恒定值、反向对比及不完整配对做边界检查。最终[CI 通过](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/52029135138)，[图和源表 artifact](https://github.com/xing9133/SingleCell-Repro-Lab/actions/runs/52029135138/artifacts/17943238153)：真实 7 图、混合人工 7 图、恒定值 3 图及拒绝异常输入全部通过；已检查真实图及混合队列森林/热图。
