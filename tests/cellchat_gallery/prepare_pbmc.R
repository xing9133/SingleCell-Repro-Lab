library(Seurat)
library(CellChat)
set.seed(42)
stopifnot(packageVersion("CellChat") >= "2.0.0")
dir.create("data/cellchat_gallery",recursive=TRUE,showWarnings=FALSE)
o <- CreateSeuratObject(Read10X("data/filtered_gene_bc_matrices/hg19/"))
o <- NormalizeData(o); o <- FindVariableFeatures(o); o <- ScaleData(o)
o <- RunPCA(o); o <- FindNeighbors(o,dims=1:10); o <- FindClusters(o,resolution=.5)
# 真实表达、算法聚类；随机分半仅测试比较流程，不是生物条件。
m <- o[[]]
m$group <- paste0("Cluster_",m$seurat_clusters)
m$condition <- ave(seq_len(nrow(m)),m$group,FUN=function(i) sample(rep(1:2,length.out=length(i))))
x <- GetAssayData(o,assay="RNA",layer="data")
infer <- function(cells,labels) {
 meta <- data.frame(group=labels,samples="PBMC3k_single_donor",row.names=cells)
 z <- createCellChat(object=x[,cells,drop=FALSE],meta=meta,group.by="group")
 z@DB <- CellChatDB.human
 z <- subsetData(z)
 z <- identifyOverExpressedGenes(z,do.fast=FALSE) # 标准 Wilcoxon；不依赖 presto
 z <- identifyOverExpressedInteractions(z)
 z <- computeCommunProb(z,type="triMean",nboot=100,seed.use=42)
 z <- filterCommunication(z,min.cells=10)
 z <- computeCommunProbPathway(z)
 z <- aggregateNet(z)
 z
}
keep <- names(which(table(m$group)>=30))
m <- m[m$group %in% keep,]
z <- infer(rownames(m),m$group)
d <- subsetCommunication(z)
stopifnot(nrow(d)>0)
f <- intersect(unique(d$source),unique(d$target))
stopifnot(length(f)>0)
focal <- f[which.max(vapply(f,function(g) sum(d$prob[d$source==g|d$target==g]),numeric(1)))]
p <- intersect(unique(d$pathway_name[d$source==focal]),unique(d$pathway_name[d$target==focal]))
stopifnot(length(p)>0)
pathway <- p[1]
saveRDS(z,"results/cellchat_final.rds")
write.csv(d,"data/cellchat_gallery/full.csv",row.names=FALSE)
write.csv(data.frame(focal=focal,pathway=pathway),"data/cellchat_gallery/parameters.csv",row.names=FALSE)
for(i in 1:2) {
 mm <- m[m$condition==i,]
 zz <- infer(rownames(mm),mm$group)
 write.csv(subsetCommunication(zz),paste0("data/cellchat_gallery/split",i,".csv"),row.names=FALSE)
}
# 第二粒度独立推断：按聚类顺序合并为演示谱系，非真实细胞注释。
major <- paste0("DemoLineage_",ceiling(match(m$group,sort(unique(m$group)))/2))
zz <- infer(rownames(m),major)
saveRDS(zz,"data/cellchat_gallery/lineages_cellchat.rds")
writeLines(c("Real PBMC3k expression; algorithmic clusters; random splits and demo lineages are not biological conditions or annotations.",capture.output(sessionInfo())),"data/cellchat_gallery/TEST_NOTICE.txt")
