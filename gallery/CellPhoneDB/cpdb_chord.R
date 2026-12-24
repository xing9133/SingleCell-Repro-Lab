# 独立弦图：原生 circlize。按 partner A/B 区隔，绝不自动加生物学方向箭头。
# Rscript cpdb_chord.R pair_summary.csv dot_source.csv out_dir [interaction_id]
library(circlize)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(3,4))
out <- args[3]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
# 1. 全局计数弦图；选择前 20 条非零组合，默认按 count 排序。
pairs <- read.csv(args[1], check.names=FALSE, stringsAsFactors=FALSE)
stopifnot(all(c("cell_pair","n_significant") %in% names(pairs)), !anyDuplicated(pairs$cell_pair))
stopifnot(all(is.na(pairs$n_significant) | is.finite(pairs$n_significant) & pairs$n_significant>=0))
pairs <- pairs[!is.na(pairs$n_significant) & pairs$n_significant>0,]
pairs <- head(pairs[order(-pairs$n_significant, pairs$cell_pair),],20)
stopifnot(nrow(pairs)>0)
split <- strsplit(pairs$cell_pair,"|",fixed=TRUE)
stopifnot(all(lengths(split)==2))
count_edges <- data.frame(from=paste0("A: ",vapply(split,"[","",1)),
                          to=paste0("B: ",vapply(split,"[","",2)),
                          value=pairs$n_significant)
write.csv(count_edges,file.path(out,"H01_count_chord_source.csv"),row.names=FALSE)
# 2. 直接调用开源 circlize，不重写弦图算法。
# 颜色代表同一个细胞类型，A/B 前缀标示 partner 位置。
draw_chord <- function(edges, title, stem) {
  sectors <- c(unique(edges$from),unique(edges$to))
  celltypes <- unique(sub("^[AB]: ","",sectors))
  palette <- setNames(hcl.colors(length(celltypes),"Dark 3"),celltypes)
  grid <- setNames(palette[sub("^[AB]: ","",sectors)],sectors)
  # 两次输出同一独立图：PDF 保持矢量，PNG 300 dpi。
  for (format in c("pdf","png")) {
    if(format=="pdf") pdf(file.path(out,paste0(stem,".pdf")),width=8,height=8,useDingbats=FALSE)
    else png(file.path(out,paste0(stem,".png")),width=8,height=8,units="in",res=300)
    circos.clear()
    par(mar=c(1,1,3,1))
    circos.par(start.degree=90, gap.after=c(rep(3,length(unique(edges$from))-1),12,
                                          rep(3,length(unique(edges$to))-1),12),
               canvas.xlim=c(-1.35,1.35),canvas.ylim=c(-1.35,1.35))
    chordDiagram(edges,order=sectors,grid.col=grid,directional=0,transparency=.42,
                 annotationTrack="grid",preAllocateTracks=list(track.height=.13),
                 col=unname(grid[edges$from]))
    circos.trackPlotRegion(track.index=1,bg.border=NA,panel.fun=function(x,y) {
      circos.text(CELL_META$xcenter,CELL_META$ylim[1],CELL_META$sector.index,
                  facing="clockwise",niceFacing=TRUE,adj=c(0,0.5),cex=.72)
    })
    title(main=title,cex.main=.95)
    mtext("Partner A/B are ordered slots, not inferred signal direction",side=1,line=-.2,cex=.72)
    circos.clear()
    dev.off()
  }
}
draw_chord(count_edges,"Qualifying interactions | link width: count","H01_count_chord")

# 3. 指定互作均值弦图（只有源表中明确符合阈值、mean>0 的行）。
source <- read.csv(args[2],check.names=FALSE,stringsAsFactors=FALSE)
stopifnot(all(c("interaction_id","interaction","cell_pair","mean","qualifies") %in% names(source)))
hit <- source[tolower(source$qualifies)=="true" & is.finite(source$mean) & source$mean>0,]
stopifnot(nrow(hit)>0)
id <- if(length(args)==4) args[4] else hit$interaction_id[1]
sub <- hit[hit$interaction_id==id,]
stopifnot(nrow(sub)>0,!anyDuplicated(sub$cell_pair))
split <- strsplit(sub$cell_pair,"|",fixed=TRUE)
stopifnot(all(lengths(split)==2))
mean_edges <- data.frame(from=paste0("A: ",vapply(split,"[","",1)),
                         to=paste0("B: ",vapply(split,"[","",2)),
                         value=sub$mean,
                         interaction_id=id)
write.csv(mean_edges,file.path(out,"H02_interaction_mean_chord_source.csv"),row.names=FALSE)
draw_chord(mean_edges[,1:3],paste0(sub$interaction[1]," | link width: CPDB mean"),"H02_interaction_mean_chord")
writeLines(c(capture.output(sessionInfo())),file.path(out,"R_sessionInfo.txt"))
