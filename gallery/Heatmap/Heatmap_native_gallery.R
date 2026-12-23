# 输入：已有 DotPlot 导出的 source_dotplot.csv 和可选 source_condition.csv
# 官方参考 https://jokergoo.github.io/ComplexHeatmap-reference/book/
library(ComplexHeatmap)
library(circlize)
library(grid)
input <- "results/dotplot_gallery/source_dotplot.csv"
out <- "results/heatmap_gallery"
gene_sets <- list(Myeloid=c("LYZ","S100A8","FCGR3A"),T=c("CD3D","CD3E"),B=c("MS4A1","CD79A"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- read.csv(input,stringsAsFactors=FALSE)
genes <- unlist(gene_sets,use.names=FALSE)
groups <- unique(d$id)
stopifnot(length(groups)>1,length(genes)>1,!anyDuplicated(genes))
matrix_from <- function(d,value,columns) {
  stopifnot(!anyDuplicated(d[c("features.plot","id")]))
  m <- matrix(NA_real_,length(genes),length(columns),dimnames=list(genes,columns))
  i <- match(d$features.plot,genes); j <- match(d$id,columns)
  ok <- !is.na(i)&!is.na(j)
  m[cbind(i[ok],j[ok])] <- d[[value]][ok]
  m
}
a <- log1p(matrix_from(d,"avg.exp",groups))
p <- matrix_from(d,"pct.exp",groups)
stopifnot(all(is.finite(a)),all(is.finite(p)),all(p>=0&p<=100))
z <- t(apply(a,1,function(x) if(sd(x)==0) rep(0,length(x)) else (x-mean(x))/sd(x)))
dimnames(z) <- dimnames(a)
module <- factor(rep(names(gene_sets),lengths(gene_sets)),levels=names(gene_sets))
cols <- setNames(hcl.colors(length(groups),"Dark 3"),groups)
cf <- colorRamp2(c(-2,0,2),c("#315C9C","#F7F7F7","#B63B42"))
pf <- colorRamp2(c(0,50,100),c("#FFFFFF","#83C6C0","#176D70"))
save_plot <- function(id,fun,w=8,h=6) {
  pdf(file.path(out,paste0(id,".pdf")),width=w,height=h)
  tryCatch(fun(),finally=dev.off())
  png(file.path(out,paste0(id,".png")),width=w,height=h,units="in",res=300)
  tryCatch(fun(),finally=dev.off())
}
ha <- function() HeatmapAnnotation(Cluster=groups,col=list(Cluster=cols))
# H01 群注释及表达热图
save_plot("H01_annotated",function() draw(Heatmap(z,name="Gene Z",col=cf,top_annotation=ha(),cluster_columns=FALSE)))
# H02 功能基因分块
save_plot("H02_modules",function() draw(Heatmap(z,name="Gene Z",col=cf,row_split=module,cluster_rows=FALSE,cluster_columns=FALSE,row_gap=unit(2,"mm"),top_annotation=ha())))
# H03 双向层次聚类
save_plot("H03_bicluster",function() draw(Heatmap(z,name="Gene Z",col=cf,cluster_rows=TRUE,cluster_columns=TRUE,top_annotation=ha())))
# H04 条件分块：真实条件存在才绘制，缺失组合留白，不填零
condition_file <- file.path(dirname(input),"source_condition.csv")
if(file.exists(condition_file)) {
  q <- read.csv(condition_file,stringsAsFactors=FALSE)
  lookup <- unique(q[c("id","cluster","condition")])
  stopifnot(!anyDuplicated(lookup$id))
  m <- matrix_from(q,"avg.exp.scaled",lookup$id)
  mx <- max(m,na.rm=TRUE); stopifnot(is.finite(mx))
  save_plot("H04_conditions",function() draw(Heatmap(m,name="log1p mean",col=colorRamp2(c(0,max(mx,1)),c("white","#176D70")),na_col="#D9D9D9",column_split=lookup$condition,cluster_rows=FALSE,cluster_columns=FALSE,column_labels=lookup$cluster,row_split=module)))
}
# H05 表达与阳性率并列，行严格对齐
save_plot("H05_expression_detection",function() draw(Heatmap(z,name="Gene Z",col=cf,row_split=module,cluster_rows=FALSE,cluster_columns=FALSE)+Heatmap(p,name="Positive (%)",col=pf,cluster_rows=FALSE,cluster_columns=FALSE)),12,6)
# H06 环形热图，功能模块为扇区
save_plot("H06_circular",function(){
  circos.clear()
  on.exit(circos.clear())
  circos.heatmap(z,split=module,col=cf,cluster=FALSE,rownames.side="outside")
  lg <- Legend(title="Gene Z",col_fun=cf)
  draw(lg,x=unit(.85,"npc"),y=unit(.1,"npc"))
},9,9)
# H07 热图加基因平均阳性率条形注释（各群等权描述）
save_plot("H07_bar_annotation",function() draw(Heatmap(z,name="Gene Z",col=cf,row_split=module,cluster_rows=FALSE,cluster_columns=FALSE,top_annotation=ha(),right_annotation=rowAnnotation(Mean_detection=anno_barplot(rowMeans(p),ylim=c(0,100),gp=gpar(fill="#447C91",col=NA))))))
write.csv(a,file.path(out,"source_log_mean.csv"))
write.csv(z,file.path(out,"source_gene_z.csv"))
write.csv(p,file.path(out,"source_detection.csv"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
# 群平均表达图不是单细胞热图，也不是样本层面的统计检验。
# 当前尚未实跑；H04 依赖条件表，H06 需视觉核验图例和扇区。
