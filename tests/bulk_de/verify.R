# Independent verification including NA and exact-threshold boundary behavior.
source("gallery/BulkRNAseq/bulk_de_gallery.R")
verify <- function(input,out,engine,nplots=7) {
  x <- read.csv(input,check.names=FALSE)
  s <- read.csv(file.path(out,"DE_source.csv"),check.names=FALSE)
  m <- switch(engine,DESeq2=c("log2FoldChange","pvalue","padj","baseMean"),
      limma=c("logFC","P.Value","adj.P.Val","AveExpr"),edgeR=c("logFC","PValue","FDR","logCPM"))
  stopifnot(identical(as.character(x$gene),as.character(s$gene)),
    isTRUE(all.equal(x[[m[1]]],s$log2FC)),isTRUE(all.equal(x[[m[2]]],s$p)),
    isTRUE(all.equal(x[[m[3]]],s$fdr)),isTRUE(all.equal(x[[m[4]]],s$abundance)))
  expected <- vapply(seq_len(nrow(x)),function(i) {
    f <- x[[m[1]]][i];q <- x[[m[3]]][i]
    if(is.na(f)||is.na(q)) return("Unknown")
    if(q<.05 && f>=1) return("Up")
    if(q<.05 && f<=-1) return("Down")
    if(q<.05) return("FDR only")
    if(abs(f)>=1) return("FC only")
    "Neither"
  },character(1))
  stopifnot(identical(s$status,expected),
            isTRUE(all.equal(s$y,pmin(-log10(s$fdr),50))))
  counts <- read.csv(file.path(out,"DE_counts.csv"))
  stopifnot(all(counts$n==vapply(counts$status,function(k) sum(expected==k),integer(1))))
  files <- list.files(out,pattern="^V[0-9]+.*\\.(pdf|png)$",full.names=TRUE)
  stopifnot(length(files)==2*nplots,all(file.info(files)$size>1000))
  cat(engine,":",nrow(x),"input rows, verified status, values, counts and",nplots,"plots\n")
}
dir.create("results",showWarnings=FALSE)
for(engine in c("DESeq2","limma","edgeR")){
  input <- file.path("data",paste0(engine,".csv"));out <- file.path("results",engine)
  bulk_de_gallery(input,out,engine,contrast="GSE52778 dex vs untreated")
  verify(input,out,engine)
}
# Explicit synthetic boundary test, not biological data.
f <- data.frame(gene=paste0("g",1:9),log2FoldChange=c(1,-1,1,-1,0.1,NA,1,0,-2),
                pvalue=c(0,.001,.05,.05,.001,NA,.01,.5,1e-90),
                padj=c(0,.001,.05,.05,.001,NA,NA,.5,1e-80),baseMean=seq_len(9),
                symbol=c("a","a",letters[3:9]))
write.csv(f,"data/boundary.csv",row.names=FALSE)
bulk_de_gallery("data/boundary.csv","results/boundary","DESeq2",contrast="Synthetic boundary test",labels=c("g1","g3","g5","g8"))
verify("data/boundary.csv","results/boundary","DESeq2")
s <- read.csv("results/boundary/DE_source.csv")
stopifnot(identical(s$status,c("Up","Down","FC only","FC only","FDR only","Unknown","Unknown","Neither","Down")),sum(s$clipped)==2,
          s$label_selected[s$gene=="g8"])
f$gene[2] <- f$gene[1];write.csv(f,"data/duplicate.csv",row.names=FALSE)
stopifnot(inherits(try(bulk_de_gallery("data/duplicate.csv","results/reject","DESeq2",contrast="invalid"),silent=TRUE),"try-error"))
