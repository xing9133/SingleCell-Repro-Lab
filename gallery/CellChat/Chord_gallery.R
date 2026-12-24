# 使用 CellChat V2 单条件 RDS 或 subsetCommunication 导出的 CSV
# 官方参考 https://jokergoo.github.io/circlize_book/book/the-chorddiagram-function.html
library(circlize)
input <- "results/cellchat_final.rds"
out <- "results/cellchat_chord_gallery"
focal <- "Microglia"
pathway <- "CCL"
lr_name <- NULL # NULL 自动选择焦点通路中总概率最高的 LR
threshold <- .05
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(grepl("[.]csv$",input,ignore.case=TRUE)) {
 d <- read.csv(input,stringsAsFactors=FALSE)
} else {
 o <- readRDS(input)
 stopifnot(inherits(o,"CellChat"),is.factor(o@idents))
 d <- CellChat::subsetCommunication(o,slot.name="net",thresh=threshold)
}
required <- c("source","target","interaction_name","pathway_name","prob","pval")
stopifnot(all(required %in% names(d)),!anyNA(d[required]),
 all(is.finite(d$prob)),all(is.finite(d$pval)),all(d$prob>=0),
 all(d$pval>=0 & d$pval<=1),!anyDuplicated(d[c("source","target","interaction_name")]))
d <- d[d$prob>0 & d$pval<threshold,required,drop=FALSE]
stopifnot(nrow(d)>0,focal %in% c(d$source,d$target))
groups <- sort(unique(c(d$source,d$target)))
palette <- setNames(hcl.colors(length(groups),"Dark 3"),groups)
status <- data.frame(id=character(),status=character())
render <- function(x,id,title,by_lr=FALSE) {
 if(!nrow(x)) {status <<- rbind(status,data.frame(id=id,status="no significant edges"));return(invisible(NULL))}
 if(by_lr) {
  x$source <- paste0(x$source," | ",x$interaction_name)
  x$target <- paste0(x$target," | ",x$interaction_name)
 }
 a <- aggregate(prob~source+target,x,sum)
 active <- sort(unique(c(a$source,a$target)))
 if(length(active)<2) {status <<- rbind(status,data.frame(id=id,status="single sector; source exported"));write.csv(a,file.path(out,paste0(id,"_edges.csv")),row.names=FALSE);return(invisible(NULL))}
 col <- palette[sub(" \\| .*","",active)]
 names(col) <- active
 draw <- function() {
  circos.clear()
  on.exit(circos.clear(),add=TRUE)
  circos.par(start.degree=90,gap.degree=min(3,180/length(active)),canvas.xlim=c(-1.2,1.2),canvas.ylim=c(-1.2,1.2))
  chordDiagram(a[,c("source","target","prob")],order=active,grid.col=col,
   directional=1,direction.type=c("diffHeight","arrows"),link.arr.type="big.arrow",
   transparency=.35,annotationTrack="grid",preAllocateTracks=list(track.height=.12))
  circos.trackPlotRegion(track.index=1,bg.border=NA,panel.fun=function(x,y){
   circos.text(CELL_META$xcenter,CELL_META$ylim[1],CELL_META$sector.index,
     facing="clockwise",niceFacing=TRUE,adj=c(0,.5),cex=.65)
  })
  title(main=title,cex.main=.9)
 }
 for(ext in c("pdf","png")) {
  file <- file.path(out,paste0(id,".",ext))
  if(ext=="pdf") pdf(file,width=10,height=10) else png(file,width=10,height=10,units="in",res=300)
  tryCatch(draw(),finally=dev.off())
 }
 write.csv(a,file.path(out,paste0(id,"_edges.csv")),row.names=FALSE)
 status <<- rbind(status,data.frame(id=id,status="rendered"))
}
render(d,"C01_global","Global interaction strength")
render(d[d$source==focal,],"C02_sender",paste(focal,"outgoing"))
render(d[d$target==focal,],"C03_receiver",paste(focal,"incoming"))
q <- d[d$pathway_name==pathway,]
render(q,"C04_pathway",pathway)
f <- q[q$source==focal | q$target==focal,]
if(is.null(lr_name)&&nrow(f)) {
 a <- aggregate(prob~interaction_name,f,sum)
 lr_name <- a$interaction_name[order(-a$prob,a$interaction_name)][1]
}
if(!is.null(lr_name)) {
 render(d[d$interaction_name==lr_name,],"C05_specific_lr",lr_name)
} else {
 status <- rbind(status,data.frame(id="C05_specific_lr",status="no focal pathway LR"))
}
write.csv(d,file.path(out,"source_significant_lr.csv"),row.names=FALSE)
write.csv(status,file.path(out,"render_status.csv"),row.names=FALSE)
write.csv(data.frame(focal=focal,pathway=pathway,lr_name=if(is.null(lr_name)) "" else lr_name,threshold=threshold),file.path(out,"parameters.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
# 每图独立归一化圆周；不可直接比较跨图带宽。自环保留，单扇区不虚构边。
# 当前未实跑，需实际图形验收。
