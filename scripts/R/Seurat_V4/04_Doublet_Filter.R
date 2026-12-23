# 04 | 人工确认后去除预测双细胞
library(Seurat)
sce <- readRDS("results/v4/03_doublet_annotated.rds")
output_dir <- "results/v4"
print(table(sce$capture_id, sce$doublet_class))
# 审核 03 的 CSV 与分数图；仅在确认后修改为 TRUE。
confirm_remove <- FALSE
if (!confirm_remove) stop("尚未确认去除。请查看 03 报告，再将 confirm_remove 改为 TRUE。")
if (anyNA(sce$doublet_class) || !all(sce$doublet_class %in% c("singlet", "doublet"))) stop("分类不完整。")
# 保留完整的原对象不覆盖；如果需手动调整判定，单独记录修订理由。
keep_cells <- colnames(sce)[sce$doublet_class == "singlet"]
removed <- sce@meta.data[sce$doublet_class == "doublet", , drop = FALSE]
removed$cell_id <- rownames(removed)
if (length(keep_cells) == 0) stop("没有剩余 singlet。")
write.csv(removed, file.path(output_dir, "04_removed_doublets.csv"), row.names = FALSE)
sce <- subset(sce, cells = keep_cells)
print(table(sce$capture_id))
saveRDS(sce, file.path(output_dir, "03_singlets.rds"))
