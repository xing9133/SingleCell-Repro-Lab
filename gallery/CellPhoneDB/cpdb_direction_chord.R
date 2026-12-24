# CellPhoneDB V5: native directionality, without rerunning inference.
# Rscript cpdb_direction_chord.R means.tsv evidence.tsv output deg [interaction_id] [alpha]
library(circlize)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Supply means, evidence, output, mode (deg/statistical), optional ID and alpha")
mode <- args[4]
if (!mode %in% c("deg", "statistical")) stop("Use deg or statistical")
alpha <- if (length(args) >= 6) as.numeric(args[6]) else 0.05
if (!is.finite(alpha) || alpha <= 0 || alpha > 1) stop("Invalid alpha")
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
# Preserve native column names, including the cell A|cell B separator.
m <- read.delim(args[1], check.names = FALSE, stringsAsFactors = FALSE)
e <- read.delim(args[2], check.names = FALSE, stringsAsFactors = FALSE)
meta <- c("id_cp_interaction","interacting_pair","partner_a","partner_b","directionality")
stopifnot(all(meta %in% names(m)), all(meta %in% names(e)),
          !anyNA(m$id_cp_interaction), !anyNA(e$id_cp_interaction),
          !anyDuplicated(m$id_cp_interaction), !anyDuplicated(e$id_cp_interaction))
i <- match(e$id_cp_interaction, m$id_cp_interaction)
stopifnot(!anyNA(i))
for (col in meta) stopifnot(identical(as.character(m[i,col]), as.character(e[,col])))
pairs <- grep("^[^|]+[|][^|]+$", names(e), value = TRUE)
stopifnot(length(pairs) > 0, all(pairs %in% names(m)))
if (mode == "statistical") stopifnot(setequal(pairs,grep("^[^|]+[|][^|]+$",names(m),value=TRUE)), nrow(m)==nrow(e))
mv <- as.matrix(m[i,pairs,drop=FALSE])
ev <- as.matrix(e[,pairs,drop=FALSE])
stopifnot(is.numeric(mv),is.numeric(ev),all(is.na(mv) | (is.finite(mv)&mv>=0)),
          all(is.na(ev) | (is.finite(ev)&ev>=0&ev<=1)))
if (mode=="deg") stopifnot(all(is.na(ev) | ev %in% c(0,1)))
# Only explicitly curated Ligand-Receptor rows have arrows. Other interaction
# classes and unknown evidence are not converted to directional links.
qual <- !is.na(mv) & !is.na(ev) & mv>0 & (if (mode=="deg") ev==1 else ev<alpha)
qual[is.na(e$directionality) | e$directionality!="Ligand-Receptor",] <- FALSE
idx <- which(qual, arr.ind=TRUE)
if (!nrow(idx)) stop("No eligible native Ligand-Receptor interactions")
cell <- strsplit(pairs[idx[,2]],"|",fixed=TRUE)
d <- data.frame(id=e$id_cp_interaction[idx[,1]],interaction=e$interacting_pair[idx[,1]],
                ligand=e$partner_a[idx[,1]],receptor=e$partner_b[idx[,1]],
                source=vapply(cell,`[`,character(1),1),target=vapply(cell,`[`,character(1),2),
                mean=mv[idx],evidence=ev[idx], stringsAsFactors=FALSE)
write.csv(d,file.path(out,"direction_source.csv"),row.names=FALSE)
# H03 counts, H04 only one selected native interaction (mean widths).
counts <- aggregate(list(value=rep(1,nrow(d))),d[c("source","target")],sum)
counts <- counts[order(-counts$value,counts$source,counts$target),]
counts <- head(counts,20)
selection <- if (length(args)>=5 && nzchar(args[5])) args[5] else names(sort(table(d$id),decreasing=TRUE))[1]
focus <- d[d$id==selection,]
if (!nrow(focus)) stop("No qualifying links for requested interaction ID")
focus <- focus[order(-focus$mean,focus$source,focus$target),]
focus <- head(focus,20)
write.csv(counts,file.path(out,"H03_links.csv"),row.names=FALSE)
write.csv(focus,file.path(out,"H04_links.csv"),row.names=FALSE)
writeLines(c(paste("mode",mode),paste("alpha",alpha),paste("interaction",selection),
             "H03: top 20 qualifying count links; H04: top 20 qualifying mean links.",
             "Prediction, not measured signal flux. Complex identities preserved."),file.path(out,"direction_manifest.txt"))
# Source and target sectors are separate to make arrow direction legible.
draw <- function(tab, title, subtitle) {
  from <- paste0("L: ",tab$source)
  to <- paste0("R: ",tab$target)
  sectors <- c(sort(unique(from)),sort(unique(to)))
  celltypes <- sort(unique(c(tab$source,tab$target)))
  colours <- setNames(hcl.colors(length(celltypes),"Dark 3"),celltypes)
  grid <- setNames(colours[sub("^[LR]: ","",sectors)],sectors)
  circos.clear()
  circos.par(start.degree=90,gap.after=c(rep(2,length(unique(from))-1),12,
                 rep(2,length(unique(to))-1),12),canvas.xlim=c(-1.30,1.30),canvas.ylim=c(-1.30,1.30))
  chordDiagram(data.frame(from=from,to=to,value=tab$value),order=sectors,grid.col=grid,
      directional=1,direction.type="arrows",link.arr.type="big.arrow",
      transparency=.42,annotationTrack="grid",preAllocateTracks=list(track.height=.16))
  circos.trackPlotRegion(track.index=1,bg.border=NA,panel.fun=function(x,y) {
    circos.text(CELL_META$xcenter,CELL_META$ylim[1],CELL_META$sector.index,
                facing="clockwise",niceFacing=TRUE,adj=c(0,0.5),cex=.58)
  })
  title(main=title,cex.main=1.15,line=0)
  mtext(subtitle,side=1,line=-.5,cex=.72)
  circos.clear()
}
rule <- if (mode=="deg") "relevance = 1; mean > 0" else paste0("P < ",alpha,"; mean > 0")
for (format in c("pdf","png")) {
  for (k in c(3,4)) {
    stem <- if (k==3) "H03_native_directed_counts" else "H04_native_directed_interaction"
    file <- file.path(out,paste0(stem,".",format))
    if (format=="pdf") pdf(file,width=8,height=8,useDingbats=FALSE) else png(file,width=8,height=8,units="in",res=300)
    par(mar=c(3,1,3,1))
    if (k==3) {
      draw(counts,"Curated ligand-receptor prediction | link counts",paste("L: ligand cell; R: receptor cell |",rule))
    } else {
      draw(data.frame(source=focus$source,target=focus$target,value=focus$mean),
           paste("Native interaction:",focus$interaction[1]),paste("Width: CPDB mean |",rule))
    }
    dev.off()
  }
}
