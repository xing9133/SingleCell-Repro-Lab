# 02 | 质控诊断、手动阈值与过滤（Seurat V4）
library(Seurat)
library(ggplot2)
sce <- readRDS("results/v4/01_raw.rds")
output_dir <- "results/v4"
DefaultAssay(sce) <- "RNA"

# 1. 计算线粒体比例：人 ^MT-，小鼠 ^mt-；Ensembl ID 需另行匹配。
mt_pattern <- "^MT-"
if (!any(grepl(mt_pattern, rownames(sce)))) stop("无匹配线粒体基因，请检查物种/基因ID。")
sce[["percent.mt"]] <- PercentageFeatureSet(sce, pattern = mt_pattern, assay = "RNA")
qc_features <- c("nFeature_RNA", "nCount_RNA", "percent.mt")
p_before <- VlnPlot(sce, features = qc_features, group.by = "capture_id", pt.size = 0, ncol = 3)
print(p_before)
ggsave(file.path(output_dir, "02_QC_before.pdf"), p_before, width = 12, height = 5)
before <- sce@meta.data[, c("capture_id", "sample_id", qc_features)]
before$cell_id <- rownames(before)
# 先看分布再继续。示例阈值不适合所有数据。

# 2. 手动调整阈值；上限默认 Inf，避免先把高 UMI 候选双细胞全部删光。
min_features <- 200
max_features <- Inf
min_counts <- 1
max_counts <- Inf
max_mt <- 15
before$keep <- before$nFeature_RNA >= min_features &
  before$nFeature_RNA <= max_features &
  before$nCount_RNA >= min_counts &
  before$nCount_RNA <= max_counts &
  before$percent.mt <= max_mt
# 不同 capture 需要不同阈值时，可修改各 capture 的 before$keep；
# 同时记录实际阈值及理由，不可用疾病结果倒推。
print(table(before$capture_id, before$keep))
write.csv(before, file.path(output_dir, "02_QC_cells.csv"), row.names = FALSE)
write.csv(as.data.frame(table(capture_id = before$capture_id, keep = before$keep)),
          file.path(output_dir, "02_QC_by_capture.csv"), row.names = FALSE)
write.csv(data.frame(mt_pattern, min_features, max_features, min_counts, max_counts, max_mt),
          file.path(output_dir, "02_QC_parameters.csv"), row.names = FALSE)
if (!any(before$keep)) stop("QC 后无细胞，请检查数据及阈值。")

# 3. 保存 QC 后对象及图
sce <- subset(sce, cells = before$cell_id[before$keep])
p_after <- VlnPlot(sce, features = qc_features, group.by = "capture_id", pt.size = 0, ncol = 3)
print(p_after)
ggsave(file.path(output_dir, "02_QC_after.pdf"), p_after, width = 12, height = 5)
saveRDS(sce, file.path(output_dir, "02_qc.rds"))
