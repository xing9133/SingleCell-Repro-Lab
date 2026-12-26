# Real airway data; VST performed only to prepare the test fixture.
suppressPackageStartupMessages({library(airway);library(DESeq2)})
data(airway)
m<-as.data.frame(SummarizedExperiment::colData(airway))
a<-SummarizedExperiment::assay(airway)
a<-a[rowSums(a>=10)>=4,,drop=FALSE]
d<-DESeq2::DESeqDataSetFromMatrix(a,m,~cell+dex)
d<-DESeq2::estimateSizeFactors(d)
v<-SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(d,blind=TRUE))
dir.create("qc_input",showWarnings=FALSE)
write.csv(data.frame(gene=rownames(v),v,check.names=FALSE),"qc_input/expression.csv",row.names=FALSE)
write.csv(data.frame(sample=rownames(m),group=as.character(m$dex),batch=as.character(m$cell)),"qc_input/meta.csv",row.names=FALSE)
source("gallery/BulkRNAseq/bulk_qc_gallery.R")
out<-"qc_results"
bulk_qc_gallery("qc_input/expression.csv","qc_input/meta.csv",out,"DESeq2 VST (blind)",top_n=40)
# Independently verify source matrices, selected rows, variance and distances.
rd<-function(f) as.matrix(read.csv(file.path(out,f),row.names=1,check.names=FALSE))
stopifnot(isTRUE(all.equal(rd("sample_Pearson.csv"),cor(v))),
 isTRUE(all.equal(rd("sample_Euclidean.csv"),as.matrix(dist(t(v))))))
z<-rd("heatmap_row_z.csv")
stopifnot(nrow(z)==40,all(abs(rowMeans(z))<1e-10),all(abs(apply(z,1,sd)-1)<1e-10),
 isTRUE(all.equal(z,t(scale(t(v[rownames(z),colnames(z),drop=FALSE]))),check.attributes=FALSE)))
p<-read.csv(file.path(out,"PCA_variance.csv"))
expected<-svd(scale(t(v),center=TRUE,scale=FALSE),nu=0,nv=0)$d^2
stopifnot(isTRUE(all.equal(p$variance_pct,100*expected/sum(expected))),abs(sum(p$variance_pct)-100)<1e-8)
# Check 7 paired exports and rejection of duplicated samples.
f<-list.files(out,pattern="^Q.*\\.(pdf|png)$",full.names=TRUE)
stopifnot(length(f)==14,all(file.info(f)$size>1000))
meta<-read.csv("qc_input/meta.csv");meta$sample[2]<-meta$sample[1]
write.csv(meta,"qc_input/invalid.csv",row.names=FALSE)
stopifnot(inherits(try(bulk_qc_gallery("qc_input/expression.csv","qc_input/invalid.csv","reject","VST"),silent=TRUE),"try-error"))
cat("Verified",nrow(v),"genes,",ncol(v),"samples, 7 independent plots; correlation, distance, row Z and PCA variance agree.\n")
