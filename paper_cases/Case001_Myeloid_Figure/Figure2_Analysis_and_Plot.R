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
if (fixture) message("TEST FIXTURE: auxiliary biological values are artificial.")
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
if (is.null(focus_clusters)) focus_clusters <- head(cluster_order, 5) # 手动选重点群，默认仅展示前5群
if (!all(focus_clusters %in% cluster_order)) stop("focus_clusters 无效")
cells$cluster <- factor(cells$cluster, levels = cluster_order)
cells$group <- factor(cells$group, levels = group_order)
palette_ref <- c("#285E87","#DF7430","#4C9C58","#9245A1","#E2B82B","#4599C1","#C84D79","#8EAE55","#927665")
pal <- setNames(if(length(cluster_order)<=length(palette_ref)) palette_ref[seq_along(cluster_order)] else hcl.colors(length(cluster_order),"Dark 3"),cluster_order)
density_cols <- c("#10101A","#33244F","#7C3A71","#CB5D53","#F6AC68","#FFF1BD")
base_theme <- theme_classic(base_size = 8) + theme(axis.line=element_line(linewidth=.3),axis.ticks=element_line(linewidth=.3),plot.title=element_text(size=8,face="bold",hjust=.5),legend.key.size=unit(3,"mm"))
xy_theme <- theme_void(base_size = 8) + theme(strip.text = element_text(face = "bold",size=7),strip.background=element_rect(fill="#EEEEEE",colour=NA),panel.spacing=unit(1,"mm"),legend.key.size=unit(2.5,"mm"))
# 只将选定基因转换为稠密矩阵，不对整个对象 as.matrix。
selected <- as.matrix(expr[genes$gene, cells$cell_id, drop = FALSE])
if (any(!is.finite(selected)) || any(selected < 0)) stop("需要非负、有限 RNA 标准化表达")
# 用户选定的基因在所有面板共享同一表达值。
long <- data.frame(cell_id = rep(cells$cell_id, each = nrow(selected)),
                   gene = rep(rownames(selected), times = ncol(selected)),
                   expression = as.vector(selected))
long <- merge(long, cells, by = "cell_id", sort = FALSE)

# ===== A 亚群 UMAP：统一亚群色板及中心标签 =====
centers <- aggregate(cbind(x,y)~cluster,cells,median)
pA <- ggplot(cells, aes(x, y, colour = cluster)) +
  geom_point(size = .38, alpha = .65) + scale_colour_manual(values = pal) +
  geom_text(data=centers,aes(label=cluster),colour="#353535",size=2.8,show.legend=FALSE) +
  guides(colour=guide_legend(override.aes=list(size=3,alpha=1))) +
  coord_equal() + labs(title = "Microglia & MDM", x = "UMAP 1", y = "UMAP 2",colour="Cell type") +
  base_theme + theme(legend.text=element_text(size=6),legend.title=element_text(size=7),
                     axis.text=element_blank(),axis.ticks=element_blank())

# ===== B/C 共用二维加权核密度（原创实现，不声称与 Nebulosa 完全等价） =====
# 先按统一 UMAP 坐标分箱，对分箱权重做可分离 Gaussian 平滑。
# 返回细胞位置上的相对密度；B 使用 RNA 表达作为权重，C 使用分组内细胞数作为权重。
# 只使用 70x70 网格，避免构建细胞×细胞距离矩阵。
nb <- 70
gx <- seq(min(cells$x),max(cells$x),length.out=nb)
gy <- seq(min(cells$y),max(cells$y),length.out=nb)
ix <- pmin(nb,pmax(1L,round((cells$x-min(gx))/diff(range(gx))*(nb-1))+1L))
iy <- pmin(nb,pmax(1L,round((cells$y-min(gy))/diff(range(gy))*(nb-1))+1L))
if (diff(range(gx))==0 || diff(range(gy))==0) stop("UMAP 坐标范围不足")
kx <- exp(-.5*(outer(seq_len(nb),seq_len(nb),"-")/2.0)^2)
ky <- kx
density_at_cells <- function(w) {
  z <- matrix(0,nb,nb)
  sums <- rowsum(matrix(w,ncol=1),ix+(iy-1L)*nb,reorder=FALSE)
  z[as.integer(rownames(sums))] <- sums[,1]
  smoothed <- kx %*% z %*% t(ky)
  v <- smoothed[cbind(ix,iy)]
  if (max(v)>0) v/max(v) else rep(0,length(v))
}

# ===== B Marker 分列密度图：每列一个亚群，每行该群的一个标志基因 =====
marker_genes <- genes$gene[!is.na(genes$marker_cluster) & nzchar(genes$marker_cluster)]
if (!length(marker_genes) || !all(genes$marker_cluster[genes$gene %in% marker_genes] %in% cluster_order)) stop("Marker 亚群错误")
markers <- genes[match(marker_genes,genes$gene),c("gene","marker_cluster")]
markers$rank <- ave(seq_len(nrow(markers)),markers$marker_cluster,FUN=seq_along)
markers <- markers[order(markers$rank,match(markers$marker_cluster,cluster_order)),]
b <- do.call(rbind,lapply(markers$gene,function(g) {
  info <- markers[match(g,markers$gene),]
  data.frame(cell_id=cells$cell_id,x=cells$x,y=cells$y,gene=g,
             marker_cluster=info$marker_cluster,rank=info$rank,density=density_at_cells(selected[g,]))
}))
b$marker_cluster <- factor(b$marker_cluster,levels=cluster_order)
b$rank <- factor(b$rank)
b <- b[order(b$density),]
# 分面条形标签为群；图内上方标注实际基因。
labels_b <- unique(b[,c("gene","marker_cluster","rank")])
labels_b$x <- mean(range(cells$x));labels_b$y <- max(cells$y)+diff(range(cells$y))*.12
pB <- ggplot(b,aes(x,y,colour=density)) + geom_point(size=.28) +
  geom_text(data=labels_b,aes(x,y,label=gene),colour="black",fontface="bold.italic",size=2.15,inherit.aes=FALSE) +
  facet_grid(rank~marker_cluster) +
  scale_colour_gradientn(colours=density_cols,limits=c(0,1),breaks=c(0,1),labels=c("Low","High"),name="Density") +
  coord_equal(ylim=c(min(cells$y),max(labels_b$y)+diff(range(cells$y))*.09)) + xy_theme +
  theme(strip.text.y=element_blank(),strip.text.x=element_text(size=7),legend.position="right")
write.csv(b[,c("cell_id","gene","density")],file.path(data_dir,"B_weighted_density.csv"),row.names=FALSE)

# ===== C 时间点/分组密度图：每组与共享 UMAP 坐标对齐 =====
dC <- do.call(rbind,lapply(group_order,function(g) {
  keep <- cells$group==g
  d <- cells[keep,]
  d$density <- density_at_cells(as.numeric(keep))[keep]
  d
}))
dC$group <- factor(dC$group,levels=group_order)
dC <- dC[order(dC$density),]
background <- cells[,c("x","y")]
pC <- ggplot(dC,aes(x,y)) +
  geom_point(data=background,aes(x,y),colour="#D7D9DB",size=.2,alpha=.45,inherit.aes=FALSE) +
  geom_point(aes(colour=density),size=.42,alpha=.85) +
  scale_colour_gradientn(colours=density_cols,limits=c(0,1),guide="none") +
  facet_wrap(~group,ncol=min(6,length(group_order))) + coord_equal() + xy_theme
write.csv(dC[,c("cell_id","group","density")],file.path(data_dir,"C_group_density.csv"),row.names=FALSE)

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
d_summary <- aggregate(pct~cluster+group,d,mean)
dplots <- lapply(focus_clusters,function(cl) {
  ss <- d_summary[d_summary$cluster==cl,]
  dd <- d[d$cluster==cl,]
  ggplot(ss,aes(group,pct)) +
    geom_col(fill="#95AFC1",colour="#4F6574",linewidth=.2,width=.73) +
    geom_point(data=dd,position=position_jitter(width=.10,height=0,seed=seed),size=.65) +
    geom_text(aes(label=sprintf("%.1f%%",pct)),size=2.0,vjust=-.45) +
    facet_wrap(~cluster) + scale_y_continuous(expand=expansion(mult=c(0,.2))) +
    labs(x=NULL,y=if (cl==focus_clusters[1]) "Cells %" else NULL) + base_theme +
    theme(axis.text.x=element_text(angle=50,hjust=1,size=6),
          strip.background=element_rect(fill=pal[cl],colour=NA),strip.text=element_text(colour="white",size=7))
})
pD <- wrap_elements(full=patchworkGrob(wrap_plots(dplots,ncol=min(5,length(dplots)))))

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
ht <- Heatmap(e, name = "Expression z", col = colorRamp2(c(-2,0,2), c("#6599B8","#FCFCFC","#D96C67")),
              cluster_rows = FALSE, cluster_columns = FALSE,row_split=row_group,
              cluster_row_slices=FALSE,column_split=e_group,cluster_column_slices=FALSE,
              row_names_side="right",row_names_gp=gpar(fontsize=7),
              row_title_gp=gpar(fontsize=7),column_title=NULL,show_column_names=FALSE,
              row_gap=unit(1.2,"mm"),column_gap=unit(.3,"mm"),
              left_annotation=rowAnnotation(Subset=row_group,col=list(Subset=pal),
                                            show_legend=FALSE,show_annotation_name=FALSE,width=unit(2.5,"mm")),
              top_annotation=HeatmapAnnotation(Subset=e_group,col=list(Subset=pal),
                                               show_legend=FALSE,show_annotation_name=FALSE,height=unit(2.5,"mm")),
              heatmap_legend_param=list(direction="horizontal",title_position="topcenter",
                                        legend_width=unit(23,"mm")),
              use_raster=FALSE)
heat_grob <- grid.grabExpr(draw(ht,heatmap_legend_side="bottom"),width=4.8,height=8.8)
pE <- wrap_elements(full=heat_grob)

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
pF <- ggplot(de, aes(delta_pct/100, avg_log2FC, colour = status)) +
  geom_point(size = .8, alpha = .65) +
  geom_hline(yintercept = c(-min_logfc,min_logfc), linetype = 2, colour = "grey60") +
  ggrepel::geom_label_repel(data=lab,aes(label=gene),size=2.1,fill="white",label.size=.12,box.padding=.15,seed=seed,max.overlaps=20,show.legend=FALSE) +
  scale_colour_manual(values = c(Up="#C65B50",Down="#3C7FA8",NS="#D4D4D4")) +
  labs(title = paste(target_cluster,"vs other subsets"), x = "Detection fraction difference",
       y = "log2 fold change") + base_theme
write.csv(de, file.path(data_dir, "F_DE.csv"), row.names = FALSE)

# ===== G 富集通路网络：读取同一 DE 对应的真实显著通路成员表 =====
# 用户在 F 后可按 README 使用 clusterProfiler 分方向富集。
# pathway, direction (Up/Down), p_adj, gene；每行是一个通路成员。
# 通路节点大小 = 成员数量；连线代表实际通路-基因成员关系，不解释为调控因果。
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
# 可视化重点：显示每个通路的真实命中基因及 membership 边，而非只显示三个孤立通路点。
# 同一基因出现在多个通路时可在各局部簇重复显示；不推断基因互作。
npath <- nrow(nodes)
nodes$x <- ((seq_len(npath)-1)%%2)*2.4
nodes$y <- -((seq_len(npath)-1)%/%2)*2.0
nodes$signed_score <- ifelse(nodes$direction=="Up",1,-1)*-log10(nodes$p_adj)
gene_nodes <- do.call(rbind,lapply(seq_len(npath),function(i) {
  g <- members[[nodes$key[i]]]
  a <- seq(0,2*pi,length.out=length(g)+1)[seq_along(g)]
  data.frame(key=nodes$key[i],gene=g,x=nodes$x[i]+.52*cos(a),y=nodes$y[i]+.52*sin(a),
             hub_x=nodes$x[i],hub_y=nodes$y[i],direction=nodes$direction[i])
}))
pG <- ggplot() +
  geom_segment(data=gene_nodes,aes(x,y,xend=hub_x,yend=hub_y),colour="#B8BFBD",linewidth=.3) +
  geom_point(data=gene_nodes,aes(x,y),colour="#A9B7B8",size=1.6) +
  geom_point(data=nodes,aes(x,y,fill=signed_score,size=n),shape=21,colour="white",stroke=.4) +
  geom_text(data=nodes,aes(x,y-.76,label=pathway),size=2.2,check_overlap=TRUE) +
  scale_fill_gradient2(low="#315A94",mid="#F7F7F7",high="#D1813D",midpoint=0,
                       name="Signed -log10 FDR") +
  scale_size_area(max_size=5,name="Pathway size") +
  coord_equal(clip="off") + theme_void(base_size=8) + theme(legend.key.size=unit(2.5,"mm"))
write.csv(gene_nodes,file.path(data_dir,"G_gene_membership_layout.csv"),row.names=FALSE)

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
  theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5),strip.text=element_text(size=7),panel.spacing.x=unit(2,"mm"))

# ===== I 导入已有 CytoTRACE2 score =====
ct <- read.csv(file.path(input_dir,"cytotrace2.csv"),stringsAsFactors=FALSE)
if (!all(c("cell_id","score") %in% names(ct)) || anyDuplicated(ct$cell_id) ||
    !setequal(ct$cell_id,cells$cell_id) || any(!is.finite(ct$score)) ||
    any(ct$score < 0 | ct$score > 1)) stop("CytoTRACE2 score 必须完整匹配细胞 ID 且在 0–1")
ct$cluster <- cells$cluster[match(ct$cell_id,cells$cell_id)]
ct_order <- names(sort(tapply(ct$score,ct$cluster,median),decreasing=TRUE))
ct$cluster <- factor(ct$cluster,levels=ct_order)
pI <- ggplot(ct,aes(cluster,score,fill=cluster)) + geom_violin(scale="width",trim=TRUE,linewidth=.25,alpha=.8) +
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
    labs(title=NULL) + scale_colour_viridis_c(option="plasma",name="Pseudotime") + xy_theme
} else {
  trajectory <- read.csv(file.path(input_dir,"fixture_trajectory.csv"),stringsAsFactors=FALSE)
  pJ <- ggplot(merge(cells,trajectory,by="cell_id"),aes(x,y,colour=pseudotime)) +
    geom_point(size=.4) + scale_colour_viridis_c(option="plasma") + coord_equal() + xy_theme +
    labs(title="Synthetic plotting fixture (no inferred graph)")
}
if (anyDuplicated(trajectory$cell_id) || !all(trajectory$cell_id %in% cells$cell_id)) stop("轨迹 ID 重复/不匹配")
trajectory$cluster <- cells$cluster[match(trajectory$cell_id,cells$cell_id)]
trajectory$finite <- is.finite(trajectory$pseudotime)
if (sum(trajectory$finite) < 10) stop("可达细胞太少，请检查根节点与分区")
write.csv(trajectory,file.path(data_dir,"J_pseudotime_all.csv"),row.names=FALSE)
t <- trajectory[trajectory$finite,]
# K 每群沿拟时序分布：密度而非绝对细胞数；不可比较峰高来推断丰度。
pK <- ggplot(t,aes(y=pseudotime,fill=cluster)) +
  geom_density(orientation="y",alpha=.75,colour=NA,na.rm=TRUE) +
  facet_wrap(~cluster,nrow=1,scales="free_x",strip.position="bottom") +
  scale_fill_manual(values=pal,guide="none") +
  labs(title=NULL,x=NULL,y="Pseudotime") + base_theme +
  theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),strip.text=element_text(angle=90,size=6),
        strip.background=element_blank(),panel.spacing=unit(.6,"mm"))

# L 标准化 RNA 表达与拟时序关系，LOESS 仅作描述性趋势
trend_genes <- genes$gene[!is.na(genes$trend) & genes$trend]
if (!length(trend_genes)) stop("没有指定趋势基因")
l <- merge(long[long$gene %in% trend_genes, c("cell_id","gene","expression")],t,by="cell_id")
pL <- ggplot(l,aes(pseudotime,expression)) + geom_point(aes(colour=cluster),size=.38,alpha=.75) +
  geom_smooth(method="loess",formula=y~x,se=FALSE,colour="black",linewidth=.6) +
  facet_wrap(~gene,scales="free_y",ncol=2) + scale_colour_manual(values=pal) +
  labs(title="Gene dynamics",x="Pseudotime",y="RNA expression") + base_theme

# ===== 保存独立 PDF 与整图；原始图不复制，采用原创分区布局 =====
panels <- list(A=pA,B=pB,C=pC,D=pD,E=pE,F=pF,G=pG,H=pH,I=pI,J=pJ,K=pK,L=pL)
w <- c(5,12,12,10,5,6,6,11,5,5,5,8)
hgt <- c(5,4,3,3.5,9,4,4,3,3,4,6,6)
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
AAABBBBBBBBB
CCCCCCCCEEEE
DDDDDDDDEEEE
FFFFGGGGEEEE
HHHHHHHHEEEE
IIIIKKKLLLLL
JJJJKKKLLLLL
"
title <- if (fixture) "TEST FIXTURE - NOT A BIOLOGICAL RESULT" else NULL
combined <- wrap_plots(panels,design=design,widths=rep(1,12),
                       heights=c(1.5,1.15,1.0,1.25,1.0,1.25,1.25)) +
  plot_annotation(title=title,tag_levels="A") &
  theme(plot.tag=element_text(face="bold",size=14),plot.margin=margin(3,3,3,3))
message("Rendering reference-informed compact A-L layout")
ggsave(file.path(output_dir,"Figure2_Combined.pdf"),combined,width=15,height=20,useDingbats=FALSE)
write.csv(cells,file.path(data_dir,"A_C_cells.csv"),row.names=FALSE)
write.csv(long[,c("cell_id","gene","expression")],file.path(data_dir,"B_L_RNA_expression.csv"),row.names=FALSE)
write.csv(prop,file.path(data_dir,"D_sample_proportions.csv"),row.names=FALSE)
write.csv(e,file.path(data_dir,"E_sampled_gene_z.csv"))
write.csv(pw,file.path(data_dir,"G_pathway_members.csv"),row.names=FALSE)
write.csv(nodes,file.path(data_dir,"G_nodes.csv"),row.names=FALSE)
write.csv(gene_nodes[,c("key","gene","x","y","hub_x","hub_y")],file.path(data_dir,"G_edges.csv"),row.names=FALSE)
write.csv(h_means,file.path(data_dir,"H_group_means.csv"))
write.csv(h_z,file.path(data_dir,"H_gene_z.csv"))
write.csv(ct,file.path(data_dir,"I_scores.csv"),row.names=FALSE)
write.csv(l,file.path(data_dir,"L_gene_dynamics.csv"),row.names=FALSE)
write.csv(data.frame(fixture,seed,target_cluster,max_cells_per_cluster,min_pct,min_logfc,max_fdr),
          file.path(output_dir,"parameters.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(output_dir,"sessionInfo.txt"))
