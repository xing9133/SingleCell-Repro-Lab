# Seurat V5 基础分析（单脚本）

[唯一正式科研脚本](Seurat_V5_Basic_Workflow.R)：在 RStudio 按章节选中执行，最终默认保存 results/v5/seurat_final.rds。不自动安装/升级 R 包。

## 使用方法
与 [V4 说明](../Seurat_V4/README.md) 相同：仓库根目录作为工作目录，复制 samples.example.csv 为 data/samples.csv，设置真实 capture、sample、condition、10x filtered matrix 路径；拿到 QC/双细胞诊断图后手动调整参数，第 4 节确认后设置 confirm_remove = TRUE。不要将未调用空滴或归一化数据直接当原始 counts。

## V5 专属区别
- 新对象明确使用 Assay5；多捕获合并后调用 JoinLayers 生成统一 counts layer。这里不进行批次整合；保留各捕获身份，并按 capture 运行 scDblFinder。
- 使用 LayerData(..., layer="counts") 提取原始整数稀疏矩阵；标记基因分析要求规范化的单一 data layer。此处不是 IntegrateLayers 工作流。
- V5 与 V4 的 UMAP、聚类及 marker 可因软件实现差异不同，不机械追求数值一致。科研脚本不强制用户降级或升级；只检查 V5 主版本。
- PBMC3k 真实数据候选 CI 环境使用 Seurat 5.0.3 / SeuratObject 5.0.2 / R 4.3，待实际 GitHub Actions 通过才能认定兼容。真实多捕获及 Windows 验收尚未完成。
- 保留必要 PDF、CSV、版本/参数及最终一个 RDS；不自动保存中间大对象。内存峰值未实测。

参考：[Seurat 官方 V5 Essential Commands](https://satijalab.org/seurat/articles/essential_commands.html)、[scDblFinder Bioconductor 3.18](https://bioconductor.org/packages/3.18/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html)。
