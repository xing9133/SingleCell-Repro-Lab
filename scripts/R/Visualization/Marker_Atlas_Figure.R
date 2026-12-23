# 论文可视化专题 01：Marker atlas（原创示例布局）
# 输入：已完成分析的 UMAP 坐标、Seurat DotPlot 数据；不重新分群或计算 DE。
# V4/V5 均可导出相同语义 CSV；无需载入大 RDS。
# 参考：https://jokergoo.github.io/ComplexHeatmap-reference/book/
# 参考：https://ggplot2.tidyverse.org/ ; https://patchwork.data-imaginist.com/
# 输出：3 张 PDF + 对应 source data；测试见 tests/visualization/
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(patchwork)
library(grid)

# ===== 1. 输入路径和数据 =====
input_dir <- "results/v5" # 修改为自己的文件夹
output_dir <- "results/visualization"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
umap <- read.csv(file.path(input_dir, "05_UMAP_coordinates.csv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
dot <- read.csv(file.path(input_dir, "06_marker_dotplot_data.csv"),
                check.names = FALSE, stringsAsFactors = FALSE)
# Seurat 的 UMAP 列名在不同版本可能大写或小写。
x_col <- grep("^umap[_.]1$", names(umap), ignore.case = TRUE, value = TRUE)
y_col <- grep("^umap[_.]2$", names(umap), ignore.case = TRUE, value = TRUE)
if (length(x_col) != 1 || length(y_col) != 1 ||
    !all(c("cell_id", "cluster") %in% names(umap))) stop("检查 UMAP 坐标及 cell_id/cluster 列")
if (!all(c("features.plot", "id", "avg.exp.scaled", "pct.exp") %in% names(dot))) {
  stop("检查 DotPlot 数据的四列")
}
cells <- data.frame(cell_id = umap$cell_id, x = umap[[x_col]],
                    y = umap[[y_col]], cluster = as.character(umap$cluster))
d <- data.frame(gene = as.character(dot$features.plot),
                cluster = as.character(dot$id),
                scaled = dot$avg.exp.scaled, pct = dot$pct.exp)
if (anyNA(cells) || anyDuplicated(cells$cell_id) ||
    !all(is.finite(cells$x)) || !all(is.finite(cells$y))) stop("UMAP 数据缺失/重复/非有限")
if (anyNA(d) || !all(is.finite(d$scaled)) || !all(is.finite(d$pct)) ||
    any(d$pct < 0 | d$pct > 100) || anyDuplicated(d[, c("gene", "cluster")])) {
  stop("DotPlot 数据有缺失、重复键、非有限值或比例不在 0–100%")
}

# ===== 2. 手动指定展示顺序和配色 =====
# 如只看感兴趣基因：genes <- c("CD3D","MS4A1","LYZ")
genes <- unique(d$gene)
# 可改成 clusters <- c("0","1","3",...)；两张输入表的分组必须同义。
clusters <- unique(d$cluster)
if (!length(genes) || !length(clusters) || anyDuplicated(genes) ||
    anyDuplicated(clusters) || !all(clusters %in% cells$cluster)) stop("检查展示顺序及分组")
d <- d[d$gene %in% genes & d$cluster %in% clusters, , drop = FALSE]
cells <- cells[cells$cluster %in% clusters, , drop = FALSE]
if (nrow(d) != length(genes) * length(clusters)) stop("缺少 gene × cluster 组合；不能填0")
d$gene <- factor(d$gene, levels = genes)
d$cluster <- factor(d$cluster, levels = clusters)
cells$cluster <- factor(cells$cluster, levels = clusters)
counts <- as.data.frame(table(cells$cluster), stringsAsFactors = FALSE)
names(counts) <- c("cluster", "n_cells")
counts$cluster <- factor(counts$cluster, levels = clusters)
cluster_colors <- setNames(grDevices::hcl.colors(length(clusters), "Dark 3"), clusters)
low_color <- "#2166AC"
mid_color <- "#F7F7F7"
high_color <- "#B2182B"
# 色阶为展示参数，不改变源数据。这里的 scaled 不是原始表达量或 logFC。
z_limit <- 2.5
z_palette <- colorRamp2(c(-z_limit, 0, z_limit), c(low_color, mid_color, high_color))
pct_palette <- colorRamp2(c(0, 50, 100), c("#FFFFFF", "#9ECAE1", "#08519C"))

# ===== 3. Figure A：并行双热图 + 顶部细胞数量注释 =====
# 显式行列顺序：同一行在两个热图表示同一个基因。
scaled_mat <- xtabs(scaled ~ gene + cluster, data = d)
pct_mat <- xtabs(pct ~ gene + cluster, data = d)
scaled_mat <- as.matrix(scaled_mat)[genes, clusters, drop = FALSE]
pct_mat <- as.matrix(pct_mat)[genes, clusters, drop = FALSE]
top <- HeatmapAnnotation(
  Cluster = clusters,
  col = list(Cluster = cluster_colors),
  "Cells" = anno_barplot(counts$n_cells, gp = gpar(fill = "#66788A", col = NA),
                        border = FALSE, height = unit(18, "mm")),
  show_annotation_name = TRUE
)
ht1 <- Heatmap(scaled_mat, name = "Scaled expression", col = z_palette,
               top_annotation = top, cluster_rows = FALSE, cluster_columns = FALSE,
               row_names_side = "left", row_names_gp = gpar(fontsize = 9),
               column_title = "Relative expression", rect_gp = gpar(col = "white", lwd = 0.5))
ht2 <- Heatmap(pct_mat, name = "Detected (%)", col = pct_palette,
               cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = FALSE,
               column_title = "Detection frequency", rect_gp = gpar(col = "white", lwd = 0.5))
pdf(file.path(output_dir, "Figure_A_Annotated_Dual_Heatmap.pdf"),
    width = max(10, length(clusters) * 0.7 + 5),
    height = max(5, length(genes) * 0.24 + 2), useDingbats = FALSE)
draw(ht1 + ht2, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()

# ===== 4. Figure B：可自由修改的表达量/检出率气泡矩阵 =====
# 面积编码检出百分比；填色编码 Seurat 按基因缩放的群均值。
# 0% 对应无点。灰色细网格辅助读取。
p_dot <- ggplot(d, aes(x = cluster, y = gene)) +
  geom_point(aes(size = pct, fill = scaled), shape = 21, color = "#505050", stroke = 0.2) +
  scale_size_area(max_size = 8, limits = c(0, 100), breaks = c(0, 25, 50, 75, 100),
                  name = "Detected (%)") +
  scale_fill_gradient2(low = low_color, mid = mid_color, high = high_color,
                       midpoint = 0, limits = c(-z_limit, z_limit),
                       oob = scales::squish, name = "Scaled expression") +
  scale_y_discrete(limits = rev(genes)) +
  labs(x = "Cluster", y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_line(color = "#EEEEEE", linewidth = 0.3),
        axis.ticks = element_blank(), legend.position = "right")
if (interactive()) print(p_dot)
ggsave(file.path(output_dir, "Figure_B_Custom_Bubble_Matrix.pdf"), p_dot,
       width = max(7, length(clusters) * 0.6 + 3),
       height = max(5, length(genes) * 0.28 + 1), useDingbats = FALSE)

# ===== 5. Figure C：UMAP + 细胞数 + 气泡图，多面板共享分组配色 =====
p_umap <- ggplot(cells, aes(x, y, color = cluster)) +
  geom_point(size = 0.45, alpha = 0.8) +
  scale_color_manual(values = cluster_colors) +
  coord_equal() + labs(x = "UMAP 1", y = "UMAP 2", color = "Cluster") +
  theme_classic(base_size = 11)
p_count <- ggplot(counts, aes(cluster, n_cells, fill = cluster)) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = cluster_colors, guide = "none") +
  labs(x = "Cluster", y = "Number of cells") + theme_classic(base_size = 11)
p <- (p_umap / p_count) | p_dot
p <- p + plot_layout(widths = c(1, 1.6)) + plot_annotation(tag_levels = "A")
if (interactive()) print(p)
ggsave(file.path(output_dir, "Figure_C_Combined_Atlas.pdf"), p,
       width = max(13, length(clusters) * 0.65 + 8),
       height = max(7, length(genes) * 0.28 + 1.5), useDingbats = FALSE)

# ===== 6. 输出作图源数据，方便审查或在其他软件排版 =====
write.csv(d, file.path(output_dir, "plot_data.csv"), row.names = FALSE)
write.csv(counts, file.path(output_dir, "cluster_counts.csv"), row.names = FALSE)
write.csv(cells, file.path(output_dir, "umap_plot_data.csv"), row.names = FALSE)
write.csv(scaled_mat, file.path(output_dir, "heatmap_scaled.csv"))
write.csv(pct_mat, file.path(output_dir, "heatmap_pct.csv"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
