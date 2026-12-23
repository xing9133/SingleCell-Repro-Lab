# 06 | 探索性 cluster marker，不进行疾病组推断
library(Seurat)
library(ggplot2)
sce <- readRDS("results/v4/04_clustered.rds")
output_dir <- "results/v4"
DefaultAssay(sce) <- "RNA"
Idents(sce) <- "seurat_clusters"
if (length(levels(Idents(sce))) < 2) stop("不足两个 cluster；不能做 cluster marker 比较。")
# 1. 修改筛选阈值。此处细胞层面 Wilcoxon 仅用于探索性注释。
min_pct <- 0.25
logfc_threshold <- 0.25
markers <- FindAllMarkers(sce, only.pos = TRUE, test.use = "wilcox",
                         min.pct = min_pct, logfc.threshold = logfc_threshold)
write.csv(markers, file.path(output_dir, "06_cluster_markers.csv"), row.names = FALSE)
write.csv(data.frame(min_pct, logfc_threshold, test = "wilcox"),
          file.path(output_dir, "06_marker_parameters.csv"), row.names = FALSE)
if (nrow(markers) == 0) stop("未得到 marker，已保存空表；如实记录，不为追求阳性强行调参。")

# 2. 每群按 avg_log2FC 选前 3 个绘图候选（不等于细胞类型注释）
markers <- markers[order(markers$cluster, -markers$avg_log2FC), ]
plot_genes <- unique(unlist(lapply(split(markers$gene, markers$cluster), head, 3)))
# 也可手动更换成参考文献中已核实的经典 marker。
p <- DotPlot(sce, features = plot_genes) + RotatedAxis()
print(p)
ggsave(file.path(output_dir, "06_marker_dotplot.pdf"), p, width = max(8, length(plot_genes)*0.35), height = 5)
write.csv(p$data, file.path(output_dir, "06_marker_dotplot_data.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "06_sessionInfo.txt"))
