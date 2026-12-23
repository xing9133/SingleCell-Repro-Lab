# Case001：参考 Wang et al. 2026 Fig.2 的原创迁移工作流
# DOI: 10.1186/s12967-026-08239-2；并非作者源码或论文结果复现
# 在已有 RNA/UMAP/亚群注释的 Seurat RDS 上运行；V5 CI，V4 待独立验证。
# 1. 配置路径、亚群、时间顺序。2. 计算 A-H。3. 导入已有潜能和轨迹。4. 组合输出。
library(Seurat)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(patchwork)
library(grid)

# ===== 0 环境、数据与手动参数 =====
input_dir <- Sys.getenv("CASE001_INPUT", "data/case001")
output_dir <- Sys.getenv("CASE001_OUTPUT", "results/case001")
target_cluster <- Sys.getenv("CASE001_TARGET", "c05") # 修改为真实目标亚群
group_order <- NULL # 例如 c("CTRL","1DPI","3DPI","7DPI","14DPI","28DPI")
cluster_order <- NULL # 例如 c("c01","c02",...,"c09")
focus_clusters <- NULL # D 选择重点亚群；NULL = 全部
seed <- 123
max_cells_per_cluster <- 300 # E 热图按亚群随机展示上限，不影响其他分析
min_pct <- 0.1
min_logfc <- 0.25
max_fdr <- 0.05
# CI 的人工潜能、轨迹、通路、分组只能用于渲染验收；默认关闭。
fixture <- identical(Sys.getenv("CASE001_FIXTURE"), "true")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
panel_dir <- file.path(output_dir, "Panels")
data_dir <- file.path(output_dir, "Source_Data")
dir.create(panel_dir, showWarnings = FALSE)
dir.create(data_dir, showWarnings = FALSE)
set.seed(seed)
sce <- readRDS(file.path(input_dir, "seurat.rds"))
genes <- read.csv(file.path(input_dir, "genes.csv"), stringsAsFactors = FALSE)
# genes.csv: gene, marker_cluster, functional_set, trend (TRUE/FALSE);
# 非 marker 的 marker_cluster 留空；无功能分类的 functional_set 留空。
if (!all(c("gene","marker_cluster","functional_set","trend") %in% names(genes)) ||
    anyNA(genes$gene) || anyDuplicated(genes$gene) ||
    !all(genes$gene %in% rownames(sce))) stop("genes.csv 字段/基因ID有误")
if (!"RNA" %in% Assays(sce)) stop("需要 RNA assay")
DefaultAssay(sce) <- "RNA"
# 已经有标准化表达数据，不自动 NormalizeData/JoinLayers。
if (packageVersion("SeuratObject") >= "5.0.0") {
  if (!identical(Layers(sce[["RNA"]], search = "data"), "data")) {
    stop("RNA data layer 缺失或拆分；请在原分析环境确认并 JoinLayers")
  }
  expr <- LayerData(sce, assay = "RNA", layer = "data")
} else {
  expr <- GetAssayData(sce, assay = "RNA", slot = "data")
}
meta <- sce[[]]
need <- c("figure_cluster","figure_group","figure_sample")
if (!all(need %in% names(meta)) || anyNA(meta[, need]) ||
    any(as.matrix(meta[, need]) == "")) stop("请准备 figure_cluster/group/sample 元数据")
um <- Embeddings(sce, "umap")
if (!setequal(rownames(um), rownames(meta)) || !setequal(colnames(expr), rownames(meta))) stop("细胞 ID 未对齐")
cells <- data.frame(cell_id = rownames(meta), x = um[rownames(meta),1], y = um[rownames(meta),2],
                    cluster = as.character(meta$figure_cluster), group = as.character(meta$figure_group),
                    sample = as.character(meta$figure_sample))
if (is.null(cluster_order)) cluster_order <- sort(unique(cells$cluster))
if (is.null(group_order)) group_order <- sort(unique(cells$group))
if (!setequal(cluster_order, cells$cluster) || !setequal(group_order, cells$group) ||
    anyDuplicated(cluster_order) || anyDuplicated(group_order) ||
    !target_cluster %in% cluster_order || length(cluster_order) < 2) stop("检查分组顺序与目标亚群")
if (is.null(focus_clusters)) focus_clusters <- cluster_order
if (!all(focus_clusters %in% cluster_order)) stop("focus_clusters 无效")
cells$cluster <- factor(cells$cluster, levels = cluster_order)
cells$group <- factor(cells$group, levels = group_order)
pal <- setNames(hcl.colors(length(cluster_order), "Dark 3"), cluster_order)
base_theme <- theme_bw(base_size = 9) + theme(panel.grid = element_blank())
xy_theme <- theme_void(base_size = 9) + theme(strip.text = element_text(face = "bold"))
# 只将选定基因转换为稠密矩阵，不对整个对象 as.matrix。
selected <- as.matrix(expr[genes$gene, cells$cell_id, drop = FALSE])
if (any(!is.finite(selected)) || any(selected < 0)) stop("需要非负、有限 RNA 标准化表达")
# 用户选定的基因在所有面板共享同一表达值。
long <- data.frame(cell_id = rep(cells$cell_id, each = nrow(selected)),
                   gene = rep(rownames(selected), times = ncol(selected)),
                   expression = as.vector(selected))
long <- merge(long, cells, by = "cell_id", sort = FALSE)

# ===== A 亚群 UMAP =====
pA <- ggplot(cells, aes(x, y, colour = cluster)) +
  geom_point(size = .35, alpha = .75) + scale_colour_manual(values = pal) +
  coord_equal() + labs(title = "Myeloid subsets", x = "UMAP 1", y = "UMAP 2") +
  theme_classic(base_size = 9)

# ===== B Marker 表达分面图 =====
# 直接将标准化表达映射到每个细胞的颜色；不是 Nebulosa KDE。
# 高表达点最后绘制，不把表达值标成密度。
marker_genes <- genes$gene[!is.na(genes$marker_cluster) & nzchar(genes$marker_cluster)]
if (!length(marker_genes) || !all(genes$marker_cluster[genes$gene %in% marker_genes] %in% cluster_order)) stop("Marker 亚群错误")
b <- long[long$gene %in% marker_genes, ]
b$gene <- factor(b$gene, levels = marker_genes)
b <- b[order(b$expression), ]
pB <- ggplot(b, aes(x, y, colour = expression)) +
  geom_point(size = .23) + facet_wrap(~gene, ncol = min(6, length(marker_genes))) +
  scale_colour_viridis_c(option = "magma", name = "RNA expression") +
  coord_equal() + xy_theme + labs(title = "Marker expression")

# ===== C 各组共享 UMAP 坐标：二维细胞密度 =====
# 各组轮廓使用相同坐标；色阶表示组内相对二维密度，不是表达量。
pC <- ggplot(cells, aes(x,y)) +
  stat_density_2d(aes(fill = after_stat(ndensity), alpha = after_stat(ndensity)),
                  geom = "raster", contour = FALSE, n = 80) +
  scale_alpha_continuous(range = c(0, 1), guide = "none") +
  geom_point(colour = "grey40", size = .12, alpha = .25) +
  scale_fill_viridis_c(option = "magma", name = "Relative density") +
  facet_wrap(~group, ncol = min(6, length(group_order))) +
  coord_equal() + xy_theme + labs(title = "Group distributions")

# ===== D 亚群比例（按独立样本保留每个点） =====
# 样本只能来自一个组；每个样本分母为该样本已纳入的全部髓系细胞。
sample_group <- unique(cells[, c("sample","group")])
if (anyDuplicated(sample_group$sample)) stop("一个 figure_sample 不应属于多个组")
prop <- as.data.frame(table(sample = cells$sample, cluster = cells$cluster))
names(prop)[3] <- "n_cells"
prop <- merge(prop, sample_group, by = "sample")
prop$total <- ave(prop$n_cells, prop$sample, FUN = sum)
prop$pct <- 100 * prop$n_cells / prop$total
prop$cluster <- factor(prop$cluster, levels = cluster_order)
prop$group <- factor(prop$group, levels = group_order)
d <- prop[prop$cluster %in% focus_clusters, ]
pD <- ggplot(d, aes(group, pct, fill = cluster)) +
  stat_summary(fun = mean, geom = "col", width = .65) +
  geom_point(position = position_jitter(width = .12, height = 0, seed = seed), size = 1) +
  facet_wrap(~cluster, scales = "free_y", ncol = min(5, length(focus_clusters))) +
  scale_fill_manual(values = pal, guide = "none") +
  labs(title = "Per-sample subset proportions", x = NULL, y = "% myeloid cells") +
  base_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ===== E 单细胞 marker 热图：固定随机采样、按基因 z-score =====
# 仅为显示随机取样；所有实际细胞仍用于比例、DE 和后续统计。
sampled <- unlist(lapply(split(cells$cell_id, cells$cluster),
                         function(ids) sample(ids, min(length(ids), max_cells_per_cluster))), use.names = FALSE)
e <- selected[marker_genes, sampled, drop = FALSE]
row_sd <- apply(e, 1, sd)
e <- e[row_sd > 0, , drop = FALSE]
if (!nrow(e)) stop("Marker 无表达方差")
e <- t(scale(t(e)))
e_group <- cells$cluster[match(colnames(e), cells$cell_id)]
row_group <- factor(genes$marker_cluster[match(rownames(e), genes$gene)], levels = cluster_order)
ht <- Heatmap(e, name = "Gene z", col = colorRamp2(c(-2,0,2), c("#315A94","white","#B4443D")),
              cluster_rows = FALSE, cluster_columns = FALSE, row_split = row_group,
              cluster_row_slices = FALSE, column_split = e_group, cluster_column_slices = FALSE,
              show_column_names = FALSE, row_names_gp = gpar(fontsize = 7),
              top_annotation = HeatmapAnnotation(Subset = e_group, col = list(Subset = pal),
                                                 show_legend = FALSE),
              use_raster = FALSE, column_title = "Sampled single cells")
heat_grob <- grid.grabExpr(draw(ht, heatmap_legend_side = "right"), width = 7, height = 5)
pE <- wrap_elements(full = heat_grob)

# ===== F 目标亚群 vs 其他：检出率差值与 log2FC =====
# 细胞层面 DE 只用于探索 marker，不能替代供体层面的疾病比较。
Idents(sce) <- "figure_cluster"
de <- FindMarkers(sce, ident.1 = target_cluster, ident.2 = NULL,
                  assay = "RNA", test.use = "wilcox", min.pct = min_pct,
                  logfc.threshold = 0, base = 2)
if (!all(c("avg_log2FC","pct.1","pct.2","p_val_adj") %in% names(de))) stop("检查 Seurat DE 输出列")
de$gene <- rownames(de)
de$delta_pct <- 100 * (de$pct.1 - de$pct.2)
de$status <- ifelse(de$p_val_adj < max_fdr & de$avg_log2FC >= min_logfc, "Up",
                    ifelse(de$p_val_adj < max_fdr & de$avg_log2FC <= -min_logfc, "Down","NS"))
lab <- de[de$gene %in% marker_genes & de$status != "NS", ]
pF <- ggplot(de, aes(delta_pct, avg_log2FC, colour = status)) +
  geom_point(size = .8, alpha = .65) +
  geom_hline(yintercept = c(-min_logfc,min_logfc), linetype = 2, colour = "grey60") +
  geom_text(data = lab, aes(label = gene), size = 2.4, check_overlap = TRUE, vjust = -.4, show.legend = FALSE) +
  scale_colour_manual(values = c(Up="#B4443D",Down="#315A94",NS="grey75")) +
  labs(title = paste(target_cluster,"vs other subsets"), x = "Detection difference (percentage points)",
       y = "log2 fold change") + base_theme
write.csv(de, file.path(data_dir, "F_DE.csv"), row.names = FALSE)

# ===== G 富集通路网络：读取同一 DE 对应的真实显著通路成员表 =====
# 用户在 F 后可按 README 使用 clusterProfiler 分方向富集。
# pathway, direction (Up/Down), p_adj, gene；每行是一个通路成员。
# 节点大小 = 成员数量；边宽 = Jaccard 重叠。不将网络解释为调控因果。
path_file <- file.path(input_dir,"pathways.csv")
if (!file.exists(path_file)) stop("F_DE.csv 已生成；请完成富集并准备 pathways.csv，再从 G 继续")
pw <- unique(read.csv(path_file, stringsAsFactors = FALSE))
if (!all(c("pathway","direction","p_adj","gene") %in% names(pw)) || !nrow(pw) ||
    anyNA(pw) || any(pw$p_adj <= 0 | pw$p_adj > 1) || !all(pw$direction %in% c("Up","Down"))) stop("通路表格式错误")
if (!fixture) {
  matched <- de$status[match(pw$gene,de$gene)]
  if (anyNA(matched) || !all(pw$direction == matched)) stop("富集基因方向与 F 不一致")
}
pw$key <- paste(pw$pathway,pw$direction,sep=" | ")
nodes <- unique(pw[,c("key","pathway","direction","p_adj")])
if (anyDuplicated(nodes$key)) stop("同一通路方向的 p_adj 应一致")
members <- split(pw$gene, pw$key)
nodes$n <- lengths(members[nodes$key])
angle <- seq(0, 2*pi, length.out = nrow(nodes)+1)[seq_len(nrow(nodes))]
nodes$x <- cos(angle)
nodes$y <- sin(angle)
edges <- data.frame(x=numeric(),y=numeric(),xend=numeric(),yend=numeric(),overlap=numeric())
if (nrow(nodes) > 1) {
  for (i in seq_len(nrow(nodes)-1)) {
    for (j in seq.int(i+1,nrow(nodes))) {
      a <- members[[nodes$key[i]]]; b <- members[[nodes$key[j]]]
      overlap <- length(intersect(a,b))/length(union(a,b))
      if (overlap > 0) edges <- rbind(edges,data.frame(x=nodes$x[i],y=nodes$y[i],xend=nodes$x[j],yend=nodes$y[j],overlap=overlap))
    }
  }
}
pG <- ggplot(nodes,aes(x,y)) +
  geom_segment(data=edges,aes(x=x,y=y,xend=xend,yend=yend,linewidth=overlap),
               inherit.aes=FALSE,colour="grey65",alpha=.7) +
  geom_point(aes(size=n,fill=-log10(p_adj),shape=direction),colour="grey20") +
  scale_shape_manual(values=c(Up=21,Down=24)) + scale_fill_viridis_c(name="-log10 FDR") +
  geom_text(aes(label=pathway),nudge_y=.16,size=2.4,check_overlap=TRUE) +
  coord_equal(xlim=c(-1.5,1.5),ylim=c(-1.4,1.4)) + theme_void(base_size=9) +
  labs(title="Pathway membership overlap",size="Genes",linewidth="Jaccard")

# ===== H 功能基因分块热图：亚群均值，按基因缩放 =====
h_genes <- genes$gene[!is.na(genes$functional_set) & nzchar(genes$functional_set)]
if (!length(h_genes)) stop("没有指定功能基因")
h_means <- sapply(cluster_order,function(cl) rowMeans(selected[h_genes,cells$cluster == cl,drop=FALSE]))
if (!is.matrix(h_means)) h_means <- matrix(h_means,nrow=length(h_genes),dimnames=list(h_genes,cluster_order))
h_sd <- apply(h_means,1,sd)
h_means <- h_means[h_sd > 0,,drop=FALSE]
if (!nrow(h_means)) stop("功能基因均值无方差")
h_z <- t(scale(t(h_means)))
h <- as.data.frame(as.table(h_z)); names(h) <- c("gene","cluster","z")
h$functional_set <- genes$functional_set[match(as.character(h$gene),genes$gene)]
pH <- ggplot(h,aes(gene,cluster,fill=z)) + geom_tile(colour="white",linewidth=.3) +
  facet_grid(~functional_set,scales="free_x",space="free_x") +
  scale_fill_gradient2(low="#315A94",mid="white",high="#B4443D",limits=c(-2,2),oob=scales::squish) +
  labs(title="Functional gene expression",x=NULL,y=NULL,fill="Gene z") + base_theme +
  theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5),strip.text=element_text(size=7))

# ===== I 导入已有 CytoTRACE2 score =====
ct <- read.csv(file.path(input_dir,"cytotrace2.csv"),stringsAsFactors=FALSE)
if (!all(c("cell_id","score") %in% names(ct)) || anyDuplicated(ct$cell_id) ||
    !setequal(ct$cell_id,cells$cell_id) || any(!is.finite(ct$score)) ||
    any(ct$score < 0 | ct$score > 1)) stop("CytoTRACE2 score 必须完整匹配细胞 ID 且在 0–1")
ct$cluster <- cells$cluster[match(ct$cell_id,cells$cell_id)]
pI <- ggplot(ct,aes(cluster,score,fill=cluster)) + geom_violin(scale="width",trim=TRUE) +
  geom_boxplot(width=.12,outlier.shape=NA,fill="white") +
  scale_fill_manual(values=pal,guide="none") + labs(title="Differentiation potential",x=NULL,y="CytoTRACE2 score") +
  base_theme + theme(axis.text.x=element_text(angle=45,hjust=1))

# ===== J-K-L 使用现有 Monocle3 对象，不在此处自动指定根或重算 =====
# 正式分析读取有根节点并已 order_cells 的 monocle3 RDS。
# CI 只允许明确标记的人工伪时间，用于渲染测试，无真实轨迹推断。
if (!fixture) {
  if (!requireNamespace("monocle3",quietly=TRUE)) stop("正式 J-L 需要与 cds 相符的 monocle3 环境")
  cds <- readRDS(file.path(input_dir,"monocle3.rds"))
  pt <- monocle3::pseudotime(cds)
  if (!all(names(pt) %in% cells$cell_id) || !length(pt)) stop("Monocle3 细胞不匹配")
  trajectory <- data.frame(cell_id=names(pt),pseudotime=as.numeric(pt))
  pJ <- monocle3::plot_cells(cds,color_cells_by="pseudotime",label_cell_groups=FALSE,
                            label_leaves=FALSE,label_branch_points=FALSE,cell_size=.4) +
    labs(title="Monocle3 trajectory")
} else {
  trajectory <- read.csv(file.path(input_dir,"fixture_trajectory.csv"),stringsAsFactors=FALSE)
  pJ <- ggplot(merge(cells,trajectory,by="cell_id"),aes(x,y,colour=pseudotime)) +
    geom_point(size=.4) + scale_colour_viridis_c() + coord_equal() + xy_theme +
    labs(title="Synthetic plotting fixture (no inferred graph)")
}
if (anyDuplicated(trajectory$cell_id) || !all(trajectory$cell_id %in% cells$cell_id)) stop("轨迹 ID 重复/不匹配")
trajectory$cluster <- cells$cluster[match(trajectory$cell_id,cells$cell_id)]
trajectory$finite <- is.finite(trajectory$pseudotime)
if (sum(trajectory$finite) < 10) stop("可达细胞太少，请检查根节点与分区")
write.csv(trajectory,file.path(data_dir,"J_pseudotime_all.csv"),row.names=FALSE)
t <- trajectory[trajectory$finite,]
# K 每群沿拟时序分布：密度而非绝对细胞数；不可比较峰高来推断丰度。
pK <- ggplot(t,aes(pseudotime,fill=cluster)) +
  geom_density(alpha=.75,colour=NA,na.rm=TRUE) +
  facet_wrap(~cluster,ncol=1,scales="free_y") +
  scale_fill_manual(values=pal,guide="none") +
  labs(title="Pseudotime distribution",x="Pseudotime",y="Density") + base_theme

# L 标准化 RNA 表达与拟时序关系，LOESS 仅作描述性趋势
trend_genes <- genes$gene[!is.na(genes$trend) & genes$trend]
if (!length(trend_genes)) stop("没有指定趋势基因")
l <- merge(long[long$gene %in% trend_genes, c("cell_id","gene","expression")],t,by="cell_id")
pL <- ggplot(l,aes(pseudotime,expression)) + geom_point(aes(colour=cluster),size=.35,alpha=.45) +
  geom_smooth(method="loess",formula=y~x,se=FALSE,colour="black",linewidth=.6) +
  facet_wrap(~gene,scales="free_y",ncol=2) + scale_colour_manual(values=pal) +
  labs(title="Gene dynamics",x="Pseudotime",y="RNA expression") + base_theme

# ===== 保存独立 PDF 与整图；原始图不复制，采用原创分区布局 =====
panels <- list(A=pA,B=pB,C=pC,D=pD,E=pE,F=pF,G=pG,H=pH,I=pI,J=pJ,K=pK,L=pL)
w <- c(6,12,12,9,8,7,7,12,6,6,5,8)
hgt <- c(5,6,4,6,6,5,5,4,4,5,8,6)
for (i in seq_along(panels)) {
  message("Rendering individual panel ", names(panels)[i])
  panel <- panels[[i]]
  if (fixture) panel <- wrap_plots(panel) + plot_annotation(title="TEST FIXTURE - NOT BIOLOGICAL INFERENCE")
  ggsave(file.path(panel_dir,paste0("Figure2",names(panels)[i],".pdf")),panel,
         width=w[i],height=hgt[i],useDingbats=FALSE)
}
# 整图用一张明确的二维布局表，不叠加嵌套 plot_layout。
# 同一字母必须形成连续矩形；行高、列宽都可以在此手动微调。
# 12 个 Panel 在大图只出现一次，顺序固定。
design <- "
AABBBB
CCCDDD
EEEFFF
EEEGGG
HHHHHH
IIJJKK
LLLLKK
"
title <- if (fixture) "TEST FIXTURE - NOT A BIOLOGICAL RESULT" else "Myeloid heterogeneity and state dynamics"
combined <- wrap_plots(panels, design = design,
                       widths = rep(1, 6), heights = c(1.4,1.35,1.2,1.2,1.05,1.45,1.5)) +
  plot_annotation(title = title, tag_levels = "A",
                  theme = theme(plot.tag = element_text(face = "bold", size = 13)))
message("Rendering combined A-L figure")
ggsave(file.path(output_dir,"Figure2_Combined.pdf"),combined,width=22,height=26,useDingbats=FALSE)
write.csv(cells,file.path(data_dir,"A_C_cells.csv"),row.names=FALSE)
write.csv(long[,c("cell_id","gene","expression")],file.path(data_dir,"B_L_RNA_expression.csv"),row.names=FALSE)
write.csv(prop,file.path(data_dir,"D_sample_proportions.csv"),row.names=FALSE)
write.csv(e,file.path(data_dir,"E_sampled_gene_z.csv"))
write.csv(pw,file.path(data_dir,"G_pathway_members.csv"),row.names=FALSE)
write.csv(nodes,file.path(data_dir,"G_nodes.csv"),row.names=FALSE)
write.csv(edges,file.path(data_dir,"G_edges.csv"),row.names=FALSE)
write.csv(h_means,file.path(data_dir,"H_group_means.csv"))
write.csv(h_z,file.path(data_dir,"H_gene_z.csv"))
write.csv(ct,file.path(data_dir,"I_scores.csv"),row.names=FALSE)
write.csv(l,file.path(data_dir,"L_gene_dynamics.csv"),row.names=FALSE)
write.csv(data.frame(fixture,seed,target_cluster,max_cells_per_cluster,min_pct,min_logfc,max_fdr),
          file.path(output_dir,"parameters.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(output_dir,"sessionInfo.txt"))
