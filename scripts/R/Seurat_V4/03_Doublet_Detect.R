# 03 | 双细胞检测：只标记，不删除（Seurat V4 / scDblFinder）
library(Seurat)
library(SingleCellExperiment)
library(scDblFinder)
library(BiocParallel)
library(ggplot2)

sce <- readRDS("results/v4/02_qc.rds")
output_dir <- "results/v4"
if (!"capture_id" %in% colnames(sce@meta.data) || anyNA(sce$capture_id)) {
  stop("需要真实 capture_id，不能以疾病组替代。")
}
# 1. 从 RNA assay 获取原始 counts，保持稀疏矩阵；不可用归一化 data。
counts <- GetAssayData(sce, assay = "RNA", slot = "counts")
if (!identical(colnames(counts), rownames(sce@meta.data))) stop("细胞名称不一致。")
if (!inherits(counts, "sparseMatrix")) stop("预期稀疏 UMI counts，请先检查输入。")
if (any(!is.finite(counts@x)) || any(counts@x < 0 | counts@x != floor(counts@x))) {
  stop("scDblFinder 需要非负整数 counts。")
}
sct <- SingleCellExperiment(assays = list(counts = counts),
                            colData = S4Vectors::DataFrame(sce@meta.data))

# 2. 参数：默认估算适合标准10x的预计比例；其他平台需单独判断。
# 例如掌握真实预期比例时可设 dbr <- 0.04（4%，不是默认建议）。
dbr <- NULL
seed <- 123
print(table(sce$capture_id))
set.seed(seed)
sct <- scDblFinder(sct, samples = "capture_id", dbr = dbr,
                   BPPARAM = SerialParam(RNGseed = seed))
# 根据细胞 ID 对齐，不能假定转换后顺序永远一致。
match_id <- match(colnames(sce), colnames(sct))
if (anyNA(match_id) || anyDuplicated(colnames(sct))) stop("双细胞结果与原对象未对齐。")
sce$doublet_score <- sct$scDblFinder.score[match_id]
sce$doublet_class <- as.character(sct$scDblFinder.class[match_id])
if (anyNA(sce$doublet_score) || anyNA(sce$doublet_class) ||
    !all(sce$doublet_class %in% c("singlet", "doublet"))) stop("存在未判定细胞。")

# 3. 各捕获批次统计及分数分布
result <- sce@meta.data[, c("capture_id", "sample_id", "nCount_RNA", "nFeature_RNA",
                              "doublet_score", "doublet_class")]
result$cell_id <- rownames(result)
tab <- table(result$capture_id, factor(result$doublet_class, levels = c("singlet", "doublet")))
summary <- data.frame(capture_id = rownames(tab), singlet = as.integer(tab[, "singlet"]),
                      doublet = as.integer(tab[, "doublet"]))
summary$doublet_fraction <- summary$doublet / (summary$singlet + summary$doublet)
print(summary)
write.csv(result, file.path(output_dir, "03_doublet_scores.csv"), row.names = FALSE)
write.csv(summary, file.path(output_dir, "03_doublet_by_capture.csv"), row.names = FALSE)
write.csv(data.frame(seed = seed, dbr = if (is.null(dbr)) "auto_10x" else as.character(dbr)),
          file.path(output_dir, "03_doublet_parameters.csv"), row.names = FALSE)
p <- ggplot(result, aes(x = doublet_score, fill = doublet_class)) +
  geom_histogram(bins = 30, position = "stack") +
  facet_wrap(~capture_id, scales = "free_y") + theme_bw()
print(p)
ggsave(file.path(output_dir, "03_doublet_scores.pdf"), p, width = 9, height = 5)
saveRDS(sce, file.path(output_dir, "03_doublet_annotated.rds"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "03_sessionInfo.txt"))
