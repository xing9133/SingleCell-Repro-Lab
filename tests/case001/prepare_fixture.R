# Public PBMC3k expression and explicitly synthetic auxiliary data for rendering only.
library(Seurat)
set.seed(123)
out <- "data/case001_fixture"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sce <- readRDS("results/v5/seurat_final.rds")
sce$figure_cluster <- as.character(Idents(sce))
# Synthetic pseudo samples from one public capture: NOT biological replicates.
sce$figure_sample <- sample(rep(paste0("fixture_sample_",1:6),length.out=ncol(sce)))
sce$figure_group <- paste0("fixture_group_", (as.integer(sub("fixture_sample_","",sce$figure_sample))+1)%/%2)
saveRDS(sce,file.path(out,"seurat.rds"))
m <- read.csv("results/v5/06_cluster_markers.csv",stringsAsFactors=FALSE)
m <- m[order(m$cluster,-m$avg_log2FC),]
m <- do.call(rbind,lapply(split(m,m$cluster),head,2))
m <- m[!duplicated(m$gene),]
g <- data.frame(gene=m$gene,marker_cluster=m$cluster,
                functional_set=paste("Fixture set",as.integer(factor(m$cluster))%%3+1),
                trend=seq_len(nrow(m))<=4)
write.csv(g,file.path(out,"genes.csv"),row.names=FALSE)
# Artificial pathway memberships; values are not enrichment statistics.
pw <- data.frame(pathway=rep(c("Fixture pathway A","Fixture pathway B","Fixture pathway C"),each=3),
                 direction=rep(c("Up","Down","Up"),each=3),
                 p_adj=rep(c(.02,.03,.04),each=3),gene=g$gene[c(1,2,3,2,3,4,3,4,5)])
write.csv(pw,file.path(out,"pathways.csv"),row.names=FALSE)
write.csv(data.frame(cell_id=colnames(sce),score=runif(ncol(sce),.05,.95)),
          file.path(out,"cytotrace2.csv"),row.names=FALSE)
write.csv(data.frame(cell_id=colnames(sce),pseudotime=runif(ncol(sce),0,30)),
          file.path(out,"fixture_trajectory.csv"),row.names=FALSE)
