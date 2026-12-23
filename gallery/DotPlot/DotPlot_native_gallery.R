# Stage 3.2: 已有 Seurat 对象直接绘图，不重新聚类
# 参考 https://satijalab.org/seurat/reference/dotplot
# 参考 https://samuel-marsh.github.io/scCustomize/reference/Clustered_DotPlot.html
library(Seurat)
library(ggplot2)
# 1. 手动参数
input <- "results/v5/seurat_final.rds"
output <- "results/dotplot_gallery"
group_col <- "seurat_clusters"
condition_col <- "condition" # 可选，真实实验分组
gene_sets <- list(Myeloid=c("LYZ","S100A8","FCGR3A"), T=c("CD3D","CD3E"), B=c("MS4A1","CD79A"))
assay <- "RNA"
dir.create(output,recursive=TRUE,showWarnings=FALSE)
obj <- readRDS(input)
genes <- unlist(gene_sets,use.names=FALSE)
stopifnot(assay %in% Assays(obj), group_col %in% colnames(obj[[]]),
          !anyDuplicated(genes), all(genes %in% rownames(obj[[assay]])))
DefaultAssay(obj) <- assay
save_plot <- function(p,id,w=9,h=5) {
  ggsave(file.path(output,paste0(id,".pdf")),p,width=w,height=h)
  ggsave(file.path(output,paste0(id,".png")),p,width=w,height=h,dpi=300)
}
base <- function(features=genes,...) DotPlot(obj,features=features,assay=assay,
  group.by=group_col,scale.by="size",...) + theme_bw(base_size=10) +
  theme(panel.grid.minor=element_blank(),axis.text.x=element_text(angle=45,hjust=1))
# D01: 经典标准化表达
p <- base(scale=TRUE)
save_plot(p,"D01_classic")
write.csv(p$data,file.path(output,"source_dotplot.csv"),row.names=FALSE)
# D02: 纵向布局
save_plot(p+coord_flip()+theme(axis.text.x=element_text(angle=0)),"D02_vertical",6,8)
# D03: 按功能基因集合分块
save_plot(base(gene_sets,scale=TRUE),"D03_gene_blocks",10,5)
# D04: 按表达模式聚类细胞群
save_plot(base(scale=TRUE,cluster.idents=TRUE),"D04_cluster_order")
# D05: 非标准化平均表达，保留 Seurat 原生转换口径
save_plot(base(scale=FALSE)+labs(color="log1p mean expression"),"D05_unscaled")
# D06: 条件分面，统一色阶；仅在真实分组存在时运行
if(condition_col %in% colnames(obj[[]])) {
  md <- obj[[]]
  stopifnot(!anyNA(md[[condition_col]]),!anyNA(md[[group_col]]))
  obj$gallery_pair <- interaction(md[[group_col]],md[[condition_col]],drop=TRUE,sep=" | ")
  q <- DotPlot(obj,features=genes,assay=assay,group.by="gallery_pair",scale=FALSE,scale.by="size")
  lookup <- unique(data.frame(id=as.character(obj$gallery_pair),cluster=as.character(md[[group_col]]),condition=as.character(md[[condition_col]])))
  stopifnot(!anyDuplicated(lookup$id))
  d <- merge(q$data,lookup,by="id",sort=FALSE)
  d$features.plot <- factor(d$features.plot,levels=genes)
  q <- ggplot(d,aes(features.plot,cluster,size=pct.exp,color=avg.exp.scaled))+
    geom_point()+facet_wrap(~condition)+scale_size_area(max_size=6,limits=c(0,100))+
    scale_color_viridis_c()+theme_bw()+theme(axis.text.x=element_text(angle=45,hjust=1))+
    labs(x=NULL,y=NULL,size="Expressing cells (%)",color="log1p mean expression")
  save_plot(q,"D06_condition_facets",12,5)
  write.csv(d,file.path(output,"source_condition.csv"),row.names=FALSE)
} else message("D06 skipped: condition column absent")
# D07: 双向聚类及注释，独立可选依赖，不自动安装
if(requireNamespace("scCustomize",quietly=TRUE)&&requireNamespace("ComplexHeatmap",quietly=TRUE)) {
  h <- scCustomize::Clustered_DotPlot(seurat_object=obj,features=genes,
    group.by=group_col,assay=assay,k=1,plot_km_elbow=FALSE)
  pdf(file.path(output,"D07_clustered.pdf"),width=10,height=7)
  tryCatch(ComplexHeatmap::draw(h),finally=dev.off())
} else message("D07 skipped: optional packages absent")
writeLines(capture.output(sessionInfo()),file.path(output,"sessionInfo.txt"))
# 注意：颜色与面积不是统计显著性；细胞不能替代生物学重复。
# 当前为 API 草案，尚未在 R 中运行验证。
