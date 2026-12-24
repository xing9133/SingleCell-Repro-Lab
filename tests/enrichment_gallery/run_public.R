# 真实公开基因排序 GSE14308 + fgsea 自带 Reactome 小鼠基因集
library(fgsea)
data(examplePathways)
data(exampleRanks)
stats <- sort(exampleRanks,decreasing=TRUE)
stopifnot(!anyDuplicated(names(stats)))
dir.create("data",showWarnings=FALSE)
# 固定 200 top/bottom 排名用于测试（不声称这些是统计显著 DEGs）
ora <- function(genes,direction) {
 r <- as.data.frame(fora(examplePathways,genes=genes,universe=names(stats),minSize=15,maxSize=500))
 r <- r[r$overlap>0,]
 # fgsea versions differ in overlap membership column; exact set intersection is invariant.
 hit <- lapply(r$pathway,function(id) intersect(examplePathways[[id]],genes))
 stopifnot(all(lengths(hit)==r$overlap))
 data.frame(contrast="Th1 vs naive (rank extremes)",direction=direction,ID=r$pathway,
  Description=sub("^[0-9]+_","",r$pathway),Count=r$overlap,
  GeneRatio=paste(r$overlap,length(genes),sep="/"),p.adjust=r$padj,
  geneID=vapply(hit,paste,FUN.VALUE=character(1),collapse="/"))
}
d <- rbind(ora(head(names(stats),200),"Up"),ora(tail(names(stats),200),"Down"))
write.csv(d,"data/ora_results.csv",row.names=FALSE)
set.seed(42)
res <- fgsea(examplePathways,stats,minSize=15,maxSize=500,gseaParam=1,scoreType="std",nproc=1)
saveRDS(list(stats=stats,pathways=examplePathways,results=res,gseaParam=1,scoreType="std"),"data/gsea_plot_input.rds")
stopifnot(system2(file.path(R.home("bin"),"Rscript"),"gallery/Enrichment/ORA_gallery.R")==0)
stopifnot(system2(file.path(R.home("bin"),"Rscript"),"gallery/Enrichment/GSEA_curve.R")==0)
out <- "results/enrichment_gallery"
for(ext in c("pdf","png")) {
 f <- list.files(out,pattern=paste0("[.]",ext,"$"),full.names=TRUE)
 stopifnot(length(f)==7,all(file.info(f)$size>1000))
}
all <- read.csv(file.path(out,"source_all_terms.csv"),check.names=FALSE)
stopifnot(isTRUE(all.equal(d,all[names(d)],check.attributes=FALSE)),
 all(abs(all$ratio-all$Count/200)<1e-10),all(all$p.adjust>=0&all$p.adjust<=1))
e <- read.csv(file.path(out,"source_overlap_edges.csv"))
up <- d[d$direction=="Up",]
hits <- setNames(strsplit(up$geneID,"/",fixed=TRUE),up$ID)
j <- vapply(seq_len(nrow(e)),function(i) length(intersect(hits[[e$from[i]]],hits[[e$to[i]]]))/
 length(union(hits[[e$from[i]]],hits[[e$to[i]]])),numeric(1))
stopifnot(isTRUE(all.equal(j,e$jaccard)))
u <- read.csv(file.path(out,"source_up_down.csv"))
stopifnot(all(abs(u$signed_logq-ifelse(u$direction=="Up",u$logq,-u$logq))<1e-10))
g <- read.csv(file.path(out,"source_gsea_selected.csv"))
i <- match(g$pathway,res$pathway)
stopifnot(!anyNA(i),isTRUE(all.equal(g$NES,res$NES[i])),isTRUE(all.equal(g$padj,res$padj[i])))
writeLines(c("Seven layouts rendered from actual published GSE14308 ranks + fgsea Reactome example.",
 "ORA uses rank extremes, not a significance-filtered DEG list; no new inference in plot scripts.",
 "Source values, gene ratios, Jaccard and GSEA NES/padj checked."),file.path(out,"VALIDATION.txt"))
