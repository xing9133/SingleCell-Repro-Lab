# Seurat V5 基础分析：在 RStudio 按章节运行，默认仅输出一个最终 RDS
# 原始 counts → QC → doublet → 归一化/聚类/UMAP → marker
# 参考：Seurat v5 Essential Commands及 scDblFinder Bioconductor 3.18 vignette
# 请先按项目 README 设置工作目录、样本表与物种；参数示例不可直接套用所有数据。
# 提示：可分段运行，长流程可手动保存当前工作区或 sce；不默认产生检查点。
# 测试状态见 Actions；此处不自动安装、升级任何包。

# =====================================================================
# 0. 环境检查
# =====================================================================
library(Seurat)
library(ggplot2)
if (packageVersion("Seurat") < "5.0.0" || packageVersion("Seurat") >= "6.0.0" ||
    packageVersion("SeuratObject") < "5.0.0" || packageVersion("SeuratObject") >= "6.0.0") {
  stop("本脚本需要 Seurat 和 SeuratObject V5；请切换独立环境。")
}
# 显式使用 Assay5，避免本地全局选项使新对象回退为旧 Assay。
options(Seurat.object.assay.version = "v5")
# 双细胞步骤需要以下两个包；缺失时单独安装对应版本。
library(SingleCellExperiment)
library(scDblFinder)
library(BiocParallel)
output_dir <- "results/v5"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
print(sessionInfo())
writeLines(capture.output(sessionInfo()), file.path(output_dir, "00_sessionInfo.txt"))

# =====================================================================
# 1. 导入数据
# =====================================================================
# 每行是一份独立 capture；未调用的空滴不能直接使用本脚本。

# 1. 修改输入路径：CSV 列名见 samples.example.csv
sample_file <- "data/samples.csv"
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

# 3. V5 合并后重新连接 RNA 的 counts layers，本流程不做批次校正。
# 不同基因 ID/参考基因组不应直接合并；捕获批次仍保存在 capture_id 中。
if (length(objects) == 1) {
  sce <- objects[[1]]
} else {
  sce <- merge(objects[[1]], y = objects[-1], merge.data = FALSE)
}
# V5 多捕获 merge 默认保留多个 layers；先 JoinLayers 再计算共同 QC 和 doublet。
if (length(Layers(sce[["RNA"]], search = "counts")) > 1) {
  sce <- JoinLayers(sce, assay = "RNA")
}
if (!inherits(sce[["RNA"]], "Assay5") || !identical(Layers(sce[["RNA"]], search = "counts"), "counts")) {
  stop("需要单一 counts layer 的 Assay5 对象。")
}
print(table(sce$capture_id))
# 合并完成后释放重复的大对象，正式分析只保留 sce。
rm(objects, obj, counts)
invisible(gc())
raw_n <- ncol(sce)
write.csv(sample_info, file.path(output_dir, "01_sample_manifest.csv"), row.names = FALSE)

# =====================================================================
# 2. 质控与人工阈值
# =====================================================================
DefaultAssay(sce) <- "RNA"

# 1. 计算线粒体比例：人 ^MT-，小鼠 ^mt-；Ensembl ID 需另行匹配。
mt_pattern <- "^MT-"
if (!any(grepl(mt_pattern, rownames(sce)))) stop("无匹配线粒体基因，请检查物种/基因ID。")
sce[["percent.mt"]] <- PercentageFeatureSet(sce, pattern = mt_pattern, assay = "RNA")
qc_features <- c("nFeature_RNA", "nCount_RNA", "percent.mt")
p_before <- VlnPlot(sce, features = qc_features, group.by = "capture_id", pt.size = 0, ncol = 3)
if (interactive()) print(p_before)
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

# 3. QC 后绘图
sce <- subset(sce, cells = before$cell_id[before$keep])
qc_n <- ncol(sce)
p_after <- VlnPlot(sce, features = qc_features, group.by = "capture_id", pt.size = 0, ncol = 3)
if (interactive()) print(p_after)
ggsave(file.path(output_dir, "02_QC_after.pdf"), p_after, width = 12, height = 5)

# 图和表已经导出，及时释放临时对象。
rm(p_before, p_after, before)
invisible(gc())

# =====================================================================
# 3. 双细胞检测（只标记）
# =====================================================================
if (!"capture_id" %in% colnames(sce@meta.data) || anyNA(sce$capture_id)) {
  stop("需要真实 capture_id，不能以疾病组替代。")
}
# 1. 从 RNA assay 获取原始 counts，保持稀疏矩阵；不可用归一化 data。
counts <- LayerData(sce, assay = "RNA", layer = "counts")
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
if (interactive()) print(p)
ggsave(file.path(output_dir, "03_doublet_scores.pdf"), p, width = 9, height = 5)
doublet_n <- sum(sce$doublet_class == "doublet")
# 已将预测结果写入 sce 元数据，释放临时 SCE/表达矩阵与绘图数据。
rm(sct, counts, match_id, result, tab, summary, p)
invisible(gc())

# =====================================================================
# 4. 人工确认并去除双细胞
# =====================================================================
print(table(sce$capture_id, sce$doublet_class))
# 审核 03 的 CSV 与分数图；仅在确认后修改为 TRUE。
confirm_remove <- FALSE
if (!confirm_remove) stop("尚未确认去除。请查看 03 报告，再将 confirm_remove 改为 TRUE。")
if (anyNA(sce$doublet_class) || !all(sce$doublet_class %in% c("singlet", "doublet"))) stop("分类不完整。")
# 原始输入文件不覆盖；双细胞评分和去除记录已导出。
keep_cells <- colnames(sce)[sce$doublet_class == "singlet"]
removed <- sce@meta.data[sce$doublet_class == "doublet", , drop = FALSE]
removed$cell_id <- rownames(removed)
if (length(keep_cells) == 0) stop("没有剩余 singlet。")
write.csv(removed, file.path(output_dir, "04_removed_doublets.csv"), row.names = FALSE)
sce <- subset(sce, cells = keep_cells)
print(table(sce$capture_id))
singlet_n <- ncol(sce)
rm(removed, keep_cells)
invisible(gc())

# =====================================================================
# 5. 归一化、PCA、聚类和 UMAP
# =====================================================================
DefaultAssay(sce) <- "RNA"

# 1. LogNormalize 和高变基因。不做自动批次校正。
nfeatures <- 2000
sce <- NormalizeData(sce, normalization.method = "LogNormalize", scale.factor = 10000)
sce <- FindVariableFeatures(sce, selection.method = "vst", nfeatures = nfeatures)
sce <- ScaleData(sce, features = VariableFeatures(sce))

# 2. PCA（根据细胞/基因数手动选择 npcs）
npcs <- 30
seed <- 123
if (npcs >= min(ncol(sce), length(VariableFeatures(sce)))) stop("PCA维度太高。")
sce <- RunPCA(sce, features = VariableFeatures(sce), npcs = npcs, seed.use = seed)
p_pca <- ElbowPlot(sce, ndims = npcs)
if (interactive()) print(p_pca)
ggsave(file.path(output_dir, "05_PCA_elbow.pdf"), p_pca, width = 6, height = 4)

# 3. 查看 elbow 和生物学结果后调整 dims、k 和 resolution
dims_use <- 1:20
k_param <- 20
resolution <- 0.5
if (max(dims_use) > npcs || k_param >= ncol(sce)) stop("dims/k.param 与数据规模不符。")
sce <- FindNeighbors(sce, dims = dims_use, k.param = k_param)
sce <- FindClusters(sce, resolution = resolution, random.seed = seed)
sce <- RunUMAP(sce, dims = dims_use, seed.use = seed)

# 4. 分别查看聚类及捕获批次，批次驱动的聚类需检查并考虑单独整合
p_umap <- DimPlot(sce, reduction = "umap", label = TRUE)
p_capture <- DimPlot(sce, reduction = "umap", group.by = "capture_id")
if (interactive()) print(p_umap)
if (interactive()) print(p_capture)
ggsave(file.path(output_dir, "05_UMAP_cluster.pdf"), p_umap, width = 7, height = 5)
ggsave(file.path(output_dir, "05_UMAP_capture.pdf"), p_capture, width = 7, height = 5)
umap <- as.data.frame(Embeddings(sce, "umap"))
umap$cell_id <- rownames(umap)
umap$cluster <- as.character(Idents(sce)[umap$cell_id])
umap$capture_id <- sce@meta.data[umap$cell_id, "capture_id"]
write.csv(umap, file.path(output_dir, "05_UMAP_coordinates.csv"), row.names = FALSE)
write.csv(data.frame(nfeatures, npcs, dims = paste(dims_use, collapse = ","), k_param, resolution, seed),
          file.path(output_dir, "05_clustering_parameters.csv"), row.names = FALSE)

rm(p_pca, p_umap, p_capture, umap)
invisible(gc())

# =====================================================================
# 6. Marker 分析及最终保存
# =====================================================================
DefaultAssay(sce) <- "RNA"
Idents(sce) <- "seurat_clusters"
# 若未来在独立整合脚本中拆分了 layers，先明确重连，不能直接用未连接的 data 做 marker。
if (!identical(Layers(sce[["RNA"]], search = "data"), "data")) stop("marker 分析需要单一标准化 data layer。")
if (length(levels(Idents(sce))) < 2) stop("不足两个 cluster；不能做 cluster marker 比较。")
# 1. 修改筛选阈值。此处细胞层面 Wilcoxon 仅用于探索性注释。
min_pct <- 0.25
logfc_threshold <- 0.25
markers <- FindAllMarkers(sce, only.pos = TRUE, test.use = "wilcox",
                         min.pct = min_pct, logfc.threshold = logfc_threshold)
write.csv(markers, file.path(output_dir, "06_cluster_markers.csv"), row.names = FALSE)
write.csv(data.frame(min_pct, logfc_threshold, test = "wilcox"),
          file.path(output_dir, "06_marker_parameters.csv"), row.names = FALSE)
if (nrow(markers) == 0) warning("未得到 marker，已保存空表；如实记录，不为追求阳性强行调参。")

# 2. 每群按 avg_log2FC 选前 3 个绘图候选（不等于细胞类型注释）
if (nrow(markers) > 0) {
markers <- markers[order(markers$cluster, -markers$avg_log2FC), ]
plot_genes <- unique(unlist(lapply(split(markers$gene, markers$cluster), head, 3)))
# 也可手动更换成参考文献中已核实的经典 marker。
p <- DotPlot(sce, features = plot_genes) + RotatedAxis()
if (interactive()) print(p)
ggsave(file.path(output_dir, "06_marker_dotplot.pdf"), p, width = max(8, length(plot_genes)*0.35), height = 5)
write.csv(p$data, file.path(output_dir, "06_marker_dotplot_data.csv"), row.names = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(output_dir, "06_sessionInfo.txt"))

# 最终对象：仅保存一次。数据中保留 counts、标准化表达、降维和聚类信息。
# 如需减小文件大小，勿未经确认删除后续分析需要的 counts。
saveRDS(sce, file.path(output_dir, 'seurat_final.rds'))
write.csv(data.frame(raw_cells = raw_n, qc_cells = qc_n, doublet_calls = doublet_n,
                     singlets = singlet_n, clusters = length(unique(sce$seurat_clusters)),
                     marker_rows = nrow(markers)), file.path(output_dir, 'analysis_summary.csv'), row.names = FALSE)
