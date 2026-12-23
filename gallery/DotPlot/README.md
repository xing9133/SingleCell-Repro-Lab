# Marker DotPlot D01–D07
运行 DotPlot_native_gallery.R 前修改 RDS、assay、group_col、gene_sets。使用已有 log-normalized RNA 数据；Seurat V5 多层对象应在原分析环境先确认 JoinLayers。不要自动升级依赖。
D01–D05 为 Seurat 原生调用，D06 使用真实 condition 分面并共享颜色与面积标度，缺少 condition 则跳过。D07 使用可选 scCustomize / ComplexHeatmap，缺少依赖则跳过。
D01–D04 色彩为基因内标准化表达；D05–D06 为 Seurat log1p 平均反变换表达。点大小代表阳性比例，不代表显著性。分面缺失组合不补零。D02 与 D01 仅布局不同，不算独立分析方法。
参考：https://satijalab.org/seurat/reference/dotplot
https://samuel-marsh.github.io/scCustomize/reference/Clustered_DotPlot.html
https://scanpy.scverse.org/en/latest/api/generated/classes/scanpy.pl.DotPlot.html
状态：已提交源码，尚未 R 实跑或视觉验收。D07 当前仅 PDF；后续需验证 V4/V5、真实多条件、长基因列表及可选依赖版本。不得将草案标记为通过。
