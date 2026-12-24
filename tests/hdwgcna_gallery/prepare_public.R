# Conventional WGCNA on real public cells, solely for CSV gallery validation.
# Not a native hdWGCNA workflow, not recommended as sample-level inference.
suppressPackageStartupMessages(library(WGCNA))
options(stringsAsFactors=FALSE)
set.seed(42)
expr <- read.csv("data/paul15_expression.csv",row.names=1,check.names=FALSE)
stopifnot(all(is.finite(as.matrix(expr))), all(goodSamplesGenes(expr,verbose=0)$goodGenes))
dir.create("data/wgcna_public",showWarnings=FALSE)
out <- "data/wgcna_public"
power <- 6 # predetermined test setting, not tuned to achieve a desired result
fit <- pickSoftThreshold(expr,powerVector=c(1,2,3,4,6,8,10,12),networkType="signed",verbose=0)$fitIndices
write.csv(data.frame(power=fit$Power,signed_R2=-sign(fit$slope)*fit$SFT.R.sq,mean_k=fit$mean.k.),file.path(out,"soft_power.csv"),row.names=FALSE)
net <- blockwiseModules(expr,power=power,networkType="signed",TOMType="signed",
                        minModuleSize=15,mergeCutHeight=.25,maxBlockSize=500,
                        numericLabels=FALSE,verbose=0,randomSeed=42)
colors <- as.character(net$colors)
mods <- sort(setdiff(unique(colors),"grey"))
stopifnot(length(mods)>=2)
me <- net$MEs[,paste0("ME",mods),drop=FALSE]
colnames(me) <- mods
kme <- cor(expr,me)
assigned <- colors!="grey"
m <- data.frame(gene=colnames(expr)[assigned],module=colors[assigned],color=colors[assigned],
                kME=kme[cbind(which(assigned),match(colors[assigned],mods))])
write.csv(m,file.path(out,"modules.csv"),row.names=FALSE)
write.csv(data.frame(cell_id=rownames(expr),me,check.names=FALSE),file.path(out,"eigengenes.csv"),row.names=FALSE)
file.copy("data/paul15_metadata.csv",file.path(out,"metadata.csv"))
# Compute the matching conventional signed TOM for explicit hub pairs.
tom <- TOMsimilarityFromExpr(expr,power=power,networkType="signed",TOMType="signed",verbose=0)
dimnames(tom) <- list(colnames(expr),colnames(expr))
hubs <- do.call(rbind,lapply(split(m,m$module),function(x) head(x[order(-x$kME,x$gene),],8)))
edges <- do.call(rbind,lapply(split(hubs$gene,hubs$module),function(g) {
  p <- t(combn(g,2))
  data.frame(gene1=p[,1],gene2=p[,2],TOM=tom[cbind(match(p[,1],rownames(tom)),match(p[,2],colnames(tom)))])
}))
write.csv(edges,file.path(out,"edges.csv"),row.names=FALSE)
cat("Actual Paul15 conventional WGCNA:",nrow(expr),"cells;",ncol(expr),"genes;",length(mods),"non-grey modules\n")
print(table(m$module))
writeLines(c("Paul15; Scanpy public dataset; conventional WGCNA, NOT hdWGCNA.",
             "400 log1p highest variance genes; signed network, fixed power 6; min module size 15; merge cut .25; seed 42.",
             "No donors or disease conditions inferred.",capture.output(sessionInfo())),"data/wgcna_provenance.txt")
