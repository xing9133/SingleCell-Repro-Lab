# CellChat V2 已完成推断的单条件对象；不重新计算通讯
# https://github.com/jinworks/CellChat
library(CellChat)
input <- "results/cellchat_final.rds"
out <- "results/cellchat_network_gallery"
focal <- "Microglia"
pathway <- "CCL"
hierarchy_receivers <- NULL # 手动设定至少2个接收组，且剩余组至少2个；V2.1.2 单组会降维报错
dir.create(out,recursive=TRUE,showWarnings=FALSE)
o <- readRDS(input)
stopifnot(inherits(o,"CellChat"),is.factor(o@idents))
groups <- levels(o@idents)
n <- as.numeric(table(o@idents))
count <- o@net$count
weight <- o@net$weight
stopifnot(identical(rownames(count),groups),identical(colnames(count),groups),
 identical(dimnames(count),dimnames(weight)),all(is.finite(count)),all(is.finite(weight)),
 all(count>=0),all(weight>=0),focal %in% groups)
stopifnot(max(count)>0,max(weight)>0)
colors <- setNames(grDevices::hcl.colors(length(groups),"Dark 3"),groups)
render <- function(id,fun,w=8,h=8) {
 pdf(file.path(out,paste0(id,".pdf")),width=w,height=h)
 tryCatch(fun(),finally=dev.off())
 png(file.path(out,paste0(id,".png")),width=w,height=h,units="in",res=300)
 tryCatch(fun(),finally=dev.off())
}
circle <- function(m,maximum,title) netVisual_circle(m,color.use=colors,
 vertex.weight=n,weight.scale=TRUE,edge.weight.max=maximum,label.edge=FALSE,title.name=title)
# N01/N02 全局计数和强度，分别使用各自量纲
render("N01_count",function() circle(count,max(count),"Interaction count"))
render("N02_weight",function() circle(weight,max(weight),"Interaction strength"))
# N03/N04 固定焦点发送/接收；与 N02 共用边宽尺度
i <- match(focal,groups)
s <- r <- weight*0
s[i,] <- weight[i,]; r[,i] <- weight[,i]
if(any(s>0)) render("N03_sender",function() circle(s,max(weight),paste(focal,"outgoing")))
if(any(r>0)) render("N04_receiver",function() circle(r,max(weight),paste(focal,"incoming")))
# N05/N06 指定通路的弦图和层级图
if(pathway %in% o@netP$pathways) {
 render("N05_pathway_chord",function() netVisual_aggregate(o,signaling=pathway,layout="chord",color.use=colors))
 if(!is.null(hierarchy_receivers)) {
  if(anyDuplicated(hierarchy_receivers)||!all(hierarchy_receivers %in% groups)||length(hierarchy_receivers)<2||length(groups)-length(hierarchy_receivers)<2) stop("N06: hierarchy_receivers 需至少2个有效组，且剩余组至少2个")
  receivers <- match(hierarchy_receivers,groups)
  render("N06_pathway_hierarchy",function() netVisual_aggregate(o,signaling=pathway,layout="hierarchy",vertex.receiver=receivers,color.use=colors))
  write.csv(data.frame(receiver=hierarchy_receivers),file.path(out,"source_hierarchy_receivers.csv"),row.names=FALSE)
 } else message("N06 skipped: explicitly choose hierarchy_receivers")
} else message("Pathway absent; N05/N06 skipped")
write.csv(count,file.path(out,"source_count.csv"))
write.csv(weight,file.path(out,"source_weight.csv"))
write.csv(s,file.path(out,"source_sender.csv"))
write.csv(r,file.path(out,"source_receiver.csv"))
write.csv(subsetCommunication(o,slot.name="netP"),file.path(out,"source_pathways.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
# 注意：推断通讯概率不等于实测配体结合或因果证据。
# 尚未实跑；层级图和弦图需检查版本及视觉效果。
