# 05 | 归一化、PCA、邻居图、聚类及 UMAP（Seurat V4）
library(Seurat)
library(ggplot2)
# 若明确无需再次检测双细胞，修改此路径并记录原因。
sce <- readRDS("results/v4/03_singlets.rds")
output_dir <- "results/v4"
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
print(p_pca)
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
print(p_umap)
print(p_capture)
ggsave(file.path(output_dir, "05_UMAP_cluster.pdf"), p_umap, width = 7, height = 5)
ggsave(file.path(output_dir, "05_UMAP_capture.pdf"), p_capture, width = 7, height = 5)
umap <- as.data.frame(Embeddings(sce, "umap"))
umap$cell_id <- rownames(umap)
umap$cluster <- as.character(Idents(sce)[umap$cell_id])
umap$capture_id <- sce@meta.data[umap$cell_id, "capture_id"]
write.csv(umap, file.path(output_dir, "05_UMAP_coordinates.csv"), row.names = FALSE)
write.csv(data.frame(nfeatures, npcs, dims = paste(dims_use, collapse = ","), k_param, resolution, seed),
          file.path(output_dir, "05_clustering_parameters.csv"), row.names = FALSE)
saveRDS(sce, file.path(output_dir, "04_clustered.rds"))
