# Stage 2.1 | 检查环境：不自动安装或升级
library(Seurat)
library(ggplot2)
if (packageVersion("Seurat") >= "5.0.0" || packageVersion("Seurat") < "4.0.0" ||
    packageVersion("SeuratObject") >= "5.0.0" || packageVersion("SeuratObject") < "4.0.0") {
  stop("本脚本需要 Seurat 和 SeuratObject V4；请切换独立环境。")
}
# 双细胞步骤需要以下两个包；缺失时单独安装对应版本。
library(SingleCellExperiment)
library(scDblFinder)
library(BiocParallel)
dir.create("results/v4", recursive = TRUE, showWarnings = FALSE)
print(sessionInfo())
writeLines(capture.output(sessionInfo()), "results/v4/00_sessionInfo.txt")
