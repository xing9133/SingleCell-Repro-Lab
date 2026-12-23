# 01 | 导入已调用细胞的 10x 原始 UMI counts（Seurat V4）
# 每行是一份独立 capture；未调用的空滴不能直接使用本脚本。
library(Seurat)

# 1. 修改输入路径：CSV 列名见 samples.example.csv
sample_file <- "data/samples.csv"
output_dir <- "results/v4"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
sample_info <- read.csv(sample_file, stringsAsFactors = FALSE)
required <- c("capture_id", "sample_id", "condition", "matrix_dir")
if (!all(required %in% names(sample_info)) || nrow(sample_info) == 0 ||
    anyNA(sample_info[, required]) || any(as.matrix(sample_info[, required]) == "") ||
    anyDuplicated(sample_info$capture_id)) {
  stop("样本表缺少列/数值，或 capture_id 重复。")
}

# 2. 按独立文库读取；这里使用循环只是为了处理多个输入目录。
# 先保留基因和细胞，在 QC 步骤做可追溯的过滤。
objects <- list()
for (i in seq_len(nrow(sample_info))) {
  counts <- Read10X(data.dir = sample_info$matrix_dir[i])
  # 多模态 10x 只选择 Gene Expression，不混用抗体/ATAC 信号
  if (is.list(counts)) counts <- counts[["Gene Expression"]]
  if (is.null(counts) || nrow(counts) == 0 || ncol(counts) == 0) stop("无 Gene Expression counts。")
  obj <- CreateSeuratObject(counts = counts, project = sample_info$capture_id[i],
                            min.cells = 0, min.features = 0)
  obj <- RenameCells(obj, add.cell.id = sample_info$capture_id[i])
  obj$capture_id <- sample_info$capture_id[i]
  obj$sample_id <- sample_info$sample_id[i]
  obj$condition <- sample_info$condition[i]
  objects[[i]] <- obj
}

# 3. 合并 counts，不做批次校正。不同基因 ID/参考基因组不应直接合并。
if (length(objects) == 1) {
  sce <- objects[[1]]
} else {
  sce <- merge(objects[[1]], y = objects[-1], merge.data = FALSE)
}
print(table(sce$capture_id))
saveRDS(sce, file.path(output_dir, "01_raw.rds"))
write.csv(sample_info, file.path(output_dir, "01_sample_manifest.csv"), row.names = FALSE)
