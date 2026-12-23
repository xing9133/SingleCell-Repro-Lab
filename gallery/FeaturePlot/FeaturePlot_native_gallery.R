# 已有 Seurat UMAP，直接绘图；不重新降维
# https://satijalab.org/seurat/reference/featureplot
# https://bioconductor.org/packages/Nebulosa
library(Seurat)
library(ggplot2)
input <- "results/v5/seurat_final.rds"
out <- "results/feature_gallery"
genes <- c("LYZ","CD3D","MS4A1")
condition <- "condition"
assay <- "RNA"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
o <- readRDS(input)
DefaultAssay(o) <- assay
stopifnot("umap" %in% Reductions(o),all(genes %in% rownames(o)),length(genes)>=2)
save <- function(p,id,w=10,h=4) {
 message("Rendering ",id," PDF")
 ggsave(file.path(out,paste0(id,".pdf")),p,width=w,height=h)
 message("Rendering ",id," PNG")
 ggsave(file.path(out,paste0(id,".png")),p,width=w,height=h,dpi=300)
}
# F01 原生连续表达图
save(FeaturePlot(o,features=genes,order=TRUE,cols=c("grey90","#2166AC")),"F01_expression")
# F02 分位数截断，改善极端值影响；不是原始绝对色阶
save(FeaturePlot(o,features=genes,order=TRUE,min.cutoff="q05",max.cutoff="q95"),"F02_quantile")
# F03 真实条件分面，同一基因跨组共享色阶
if(condition %in% colnames(o[[]])) {
 stopifnot(!anyNA(o[[]][[condition]]))
 save(FeaturePlot(o,features=genes,split.by=condition,keep.scale="feature",order=TRUE),"F03_conditions",12,8)
}
# F04 双基因表达混色，非统计共定位检验
save(FeaturePlot(o,features=genes[1:2],blend=TRUE,order=TRUE),"F04_blend",12,4)
# F05 阳性细胞定位；阈值为 log-normalized expression > 0
d <- FetchData(o,vars=genes)
u <- Embeddings(o,"umap")
stopifnot(setequal(rownames(d),rownames(u)))
d <- d[rownames(u),,drop=FALSE]
long <- do.call(rbind,lapply(genes,function(g) data.frame(cell_id=rownames(u),x=u[,1],y=u[,2],gene=g,expression=d[[g]],positive=d[[g]]>0)))
stopifnot(all(is.finite(long$expression)))
long <- long[order(long$positive),]
save(ggplot(long,aes(x,y,color=positive))+geom_point(size=.35)+facet_wrap(~gene)+scale_color_manual(values=c("FALSE"="grey85","TRUE"="#B33B46"))+coord_equal()+theme_classic(),"F05_positive")
# F06 Nebulosa 加权密度；不是每个细胞的表达量
# F07 联合密度；不是共表达显著性检验
if(requireNamespace("Nebulosa",quietly=TRUE)) {
 plots <- Nebulosa::plot_density(o,features=genes,reduction="umap",combine=FALSE)
 plots <- lapply(plots, function(p) p + ggplot2::labs(colour="Density", color="Density"))
 save(patchwork::wrap_plots(plots),"F06_density")
 plots <- Nebulosa::plot_density(o,features=genes[1:2],reduction="umap",joint=TRUE,combine=FALSE)
 plots <- lapply(plots, function(p) p + ggplot2::labs(colour="Density", color="Density"))
 save(patchwork::wrap_plots(plots),"F07_joint_density",12,4)
} else message("F06/F07 skipped: Nebulosa unavailable")
write.csv(long,file.path(out,"source_expression.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
# 草案：需真实数据运行及视觉检查；V5 多层 RNA 需在原环境确认 JoinLayers。
