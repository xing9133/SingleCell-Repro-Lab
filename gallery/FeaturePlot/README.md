# FeaturePlot / Nebulosa F01–F07
在原 Seurat 环境读取已完成 UMAP 的 RDS，修改脚本顶部 input、genes、condition、assay。RNA 应已有 log-normalized data；V5 多层数据先在原环境核对 JoinLayers。不要自动安装或升级包。
| ID | 方法 | 解释 |
|---|---|---|
| F01 | FeaturePlot | 连续表达 |
| F02 | FeaturePlot q05/q95 | 分位数截断，不是完整绝对色阶 |
| F03 | split.by + keep.scale=feature | 同一基因跨条件共享色阶；不同基因不一定可比 |
| F04 | blend | 双基因混色，非统计共定位 |
| F05 | expression > 0 | 检测阳性，非生物学阳性阈值 |
| F06 | Nebulosa plot_density | 表达加权密度，非单细胞表达值 |
| F07 | Nebulosa joint | 联合密度，非共表达显著性 |
无 condition 跳过 F03；无 Nebulosa 跳过 F06/F07。测试环境要求七图全部生成。人工条件只用于布局演示。
输出 PDF、300 DPI PNG、逐细胞表达与坐标 CSV、sessionInfo。当前 CSV 不包含密度网格，不能作为密度数值的完整复现记录；后续需补充参数和密度输出检查。
参考：https://satijalab.org/seurat/reference/featureplot
https://bioconductor.org/packages/Nebulosa
CI: https://github.com/xing9133/SingleCell-Repro-Lab/actions/workflows/gallery-featureplot.yml
当前状态：源码和 CI 已提交，等待运行结果及人工视觉验收。
