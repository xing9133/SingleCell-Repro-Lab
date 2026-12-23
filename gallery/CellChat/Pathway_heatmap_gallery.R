# CellChat V2 单条件对象，或显著 LR CSV。使用 ComplexHeatmap
library(ComplexHeatmap)
library(circlize)
library(grid)
input <- "results/cellchat_final.rds"
out <- "results/cellchat_heatmap_gallery"
focal <- "Microglia"
pathway <- "CCL"
threshold <- .05
top_n <- 25L
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(grepl("[.]csv$",input,ignore.case=TRUE)) {
 d <- read.csv(input,stringsAsFactors=FALSE)
} else {
 o <- readRDS(input)
 stopifnot(inherits(o,"CellChat"),is.factor(o@idents))
 d <- CellChat::subsetCommunication(o,slot.name="net",thresh=threshold)
}
req <- c("source","target","interaction_name","pathway_name","prob","pval")
stopifnot(all(req %in% names(d)),!anyNA(d[req]),all(is.finite(d$prob)),
 all(is.finite(d$pval)),all(d$prob>=0),all(d$pval>=0&d$pval<=1),
 !anyDuplicated(d[c("source","target","interaction_name")]))
d <- d[d$prob>0&d$pval<threshold,req,drop=FALSE]
stopifnot(nrow(d)>0)
groups <- sort(unique(c(d$source,d$target)))
if(exists("o",inherits=FALSE)) groups <- levels(o@idents)
stopifnot(focal %in% groups)
tot <- aggregate(prob~pathway_name,d,sum)
paths <- head(tot$pathway_name[order(-tot$prob,tot$pathway_name)],top_n)
# 同一显著 LR 筛选口径；零表示无通过筛选的边，不代表生物学不存在
mat <- function(side) {
 x <- d[d$pathway_name %in% paths,,drop=FALSE]
 x$pathway_name <- factor(x$pathway_name,levels=paths)
 x$cell <- factor(x[[side]],levels=groups)
 as.matrix(xtabs(prob~pathway_name+cell,x))
}
a <- mat("source"); b <- mat("target")
stopifnot(isTRUE(all.equal(rowSums(a),rowSums(b))))
mx <- max(a,b)
cf <- colorRamp2(c(0,mx/2,mx),c("#FFFFFF","#82B6B1","#154E65"))
cols <- setNames(hcl.colors(length(groups),"Dark 3"),groups)
ha <- function() HeatmapAnnotation(Cell=groups,col=list(Cell=cols),show_legend=FALSE)
hm <- function(x,name,cf,annotation=TRUE) Heatmap(x,name=name,col=cf,
 cluster_rows=FALSE,cluster_columns=FALSE,
 top_annotation=if(annotation) ha() else NULL,
 row_names_gp=gpar(fontsize=9),column_names_gp=gpar(fontsize=9))
render <- function(id,fun,w=9,h=max(5,length(paths)*.27+2)) {
 for(ext in c("pdf","png")) {
  f <- file.path(out,paste0(id,".",ext))
  if(ext=="pdf") pdf(f,width=w,height=h) else png(f,width=w,height=h,units="in",res=300)
  tryCatch(fun(),finally=dev.off())
 }
}
render("P01_outgoing",function() draw(hm(a,"Outgoing sum",cf)))
render("P02_incoming",function() draw(hm(b,"Incoming sum",cf)))
# P03 并列相同量纲、共用色阶
render("P03_joint_absolute",function() draw(hm(a,"Outgoing",cf)+hm(b,"Incoming",cf)),14)
# P04 每条通路的发送/接收共享行最大值，保留方向相对强度
den <- apply(cbind(a,b),1,max); den[den==0] <- 1
ar <- sweep(a,1,den,"/"); br <- sweep(b,1,den,"/")
rc <- colorRamp2(c(0,.5,1),c("white","#F2C66D","#A73545"))
render("P04_joint_relative",function() draw(hm(ar,"Out relative",rc)+hm(br,"In relative",rc)),14)
# P05 焦点细胞净方向：发送和接收概率之差，非差异显著性
delta <- a[,focal]-b[,focal]
m <- matrix(delta,ncol=1,dimnames=list(paths,focal))
lim <- max(abs(delta)); if(lim==0) lim <- 1
render("P05_focal_balance",function() draw(hm(m,"Out minus in",colorRamp2(c(-lim,0,lim),c("#315C9C","white","#B63B42")),FALSE)),6)
# P06 特定通路发送到接收矩阵
q <- d[d$pathway_name==pathway,,drop=FALSE]
if(nrow(q)) {
 q$source <- factor(q$source,levels=groups); q$target <- factor(q$target,levels=groups)
 m <- as.matrix(xtabs(prob~source+target,q))
 write.csv(m,file.path(out,"source_pathway_matrix.csv"))
 render("P06_pathway_matrix",function() draw(Heatmap(m,name="Pathway sum",col=colorRamp2(c(0,max(m)/2,max(m)),c("white","#82B6B1","#154E65")),cluster_rows=FALSE,cluster_columns=FALSE)),8,8)
}
for(n in c("a","b","ar","br")) write.csv(get(n),file.path(out,paste0("source_",n,".csv")))
write.csv(d,file.path(out,"source_significant_lr.csv"),row.names=FALSE)
write.csv(data.frame(focal=focal,pathway=pathway,threshold=threshold,top_n=top_n),file.path(out,"parameters.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
# 与 CellChat 原生中心性角色热图不同：这里明确使用显著 LR 概率求和，不称为中心性。
# 当前未实跑；需要真实 RDS 及视觉验收。
