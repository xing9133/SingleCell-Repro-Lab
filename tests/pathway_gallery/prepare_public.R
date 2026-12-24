# Native UCell, AUCell and GSVA on genuine PBMC expression for validation.
# Not native scMetabolism execution. No diagnosis or sample labels are invented.
suppressPackageStartupMessages(library(Matrix))
set.seed(42)
x <- as(readMM("data/counts.mtx"),"CsparseMatrix")
genes <- readLines("data/genes.tsv"); cells <- readLines("data/cells.tsv")
stopifnot(length(genes)==nrow(x),length(cells)==ncol(x),!anyDuplicated(genes),!anyDuplicated(cells))
dimnames(x) <- list(genes,cells)
meta <- read.csv("data/metadata.csv",check.names=FALSE)
stopifnot(identical(meta$cell_id,cells))
gmt <- strsplit(readLines("data/KEGG_metabolism_nc.gmt"),"\t",fixed=TRUE)
names(gmt) <- vapply(gmt,function(a) a[1],character(1))
selected <- c("Glycolysis / Gluconeogenesis","Citrate cycle (TCA cycle)","Pentose phosphate pathway",
              "Oxidative phosphorylation","Fatty acid degradation","Steroid biosynthesis")
stopifnot(all(selected %in% names(gmt)))
sets <- lapply(gmt[selected],function(a) unique(a[-c(1,2)]))
coverage <- data.frame(pathway=names(sets),source_genes=lengths(sets),
                       matched_genes=vapply(sets,function(a) sum(a %in% genes),integer(1)))
stopifnot(all(coverage$matched_genes>=10))
write.csv(coverage,"data/gene_set_coverage.csv",row.names=FALSE)
# UCell native scoring, full count matrix, fixed rank limit.
u <- as.data.frame(UCell::ScoreSignatures_UCell(x,features=sets,maxRank=1500,ncores=1,name=""))
stopifnot(setequal(rownames(u),cells),setequal(colnames(u),selected))
write.csv(data.frame(cell_id=cells,u[cells,selected,drop=FALSE],check.names=FALSE),"data/ucell.csv",row.names=FALSE)

# AUCell native ranking and AUC, fixed top 5% rank cutoff.
set.seed(42)
rankings <- AUCell::AUCell_buildRankings(x,plotStats=FALSE,verbose=FALSE)
auc_rank <- ceiling(.05*nrow(x))
a <- t(as.matrix(AUCell::getAUC(AUCell::AUCell_calcAUC(sets,rankings,aucMaxRank=auc_rank))))
stopifnot(setequal(rownames(a),cells),setequal(colnames(a),selected))
write.csv(data.frame(cell_id=cells,a[cells,selected,drop=FALSE],check.names=FALSE),"data/aucell.csv",row.names=FALSE)
rm(rankings); gc()

# GSVA independent real-cell subset: at most 50 cells per original annotated cluster.
set.seed(42)
sel <- unlist(lapply(split(seq_len(nrow(meta)),meta$celltype),function(i) sample(i,min(50,length(i)))))
sel <- sort(sel)
xx <- x[,sel,drop=FALSE]
keep <- Matrix::rowSums(xx>0)>=3
dense <- as.matrix(xx[keep,,drop=FALSE])
dense <- log1p(sweep(dense,2,Matrix::colSums(xx),"/")*1e4)
if("gsvaParam" %in% getNamespaceExports("GSVA")) {
  param <- GSVA::gsvaParam(dense,sets,kcdf="Gaussian",minSize=5)
  g <- GSVA::gsva(param,verbose=FALSE)
} else {
  g <- GSVA::gsva(dense,sets,method="gsva",kcdf="Gaussian",min.sz=5,parallel.sz=1,verbose=FALSE)
}
g <- t(as.matrix(g))
stopifnot(setequal(rownames(g),cells[sel]),setequal(colnames(g),selected))
write.csv(data.frame(cell_id=cells[sel],g[cells[sel],selected,drop=FALSE],check.names=FALSE),"data/gsva.csv",row.names=FALSE)
write.csv(meta[sel,],"data/metadata_gsva.csv",row.names=FALSE)
cat("Actual PBMC:",length(cells),"cells;",length(genes),"genes;",length(sets),"pathways; GSVA subset:",length(sel),"cells\n")
writeLines(c("10x PBMC3k raw counts, matched Scanpy preprocessed louvain labels and UMAP.",
             "scMetabolism public KEGG GMT fixed commit; native UCell/AUCell and GSVA, not native scMetabolism.",
             "UCell maxRank=1500; AUCell aucMaxRank=5% of genes; GSVA log1p library normalized subset, Gaussian kernel.",
             "No sample/condition (one public PBMC dataset). No cross-method raw score comparisons.",
             capture.output(sessionInfo())),"data/public_provenance.txt")
