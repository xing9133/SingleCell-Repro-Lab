# CI only: Himes et al. airway (GSE52778); paired cell line, dex treatment.
suppressPackageStartupMessages({library(airway);library(DESeq2);library(limma);library(edgeR)})
data(airway)
cts <- SummarizedExperiment::assay(airway)
meta <- as.data.frame(SummarizedExperiment::colData(airway))
meta$dex <- relevel(factor(meta$dex),"untrt")
meta$cell <- factor(meta$cell)
stopifnot(identical(colnames(cts),rownames(meta)))
# Same independently defined filter and model across engines. This is validation, not mandatory user workflow.
keep <- rowSums(cts>=10)>=4
cts <- cts[keep,,drop=FALSE]
dir.create("data",showWarnings=FALSE)
dds <- DESeq2::DESeqDataSetFromMatrix(cts,meta,~cell+dex)
dds <- DESeq2::DESeq(dds,quiet=TRUE)
res <- as.data.frame(DESeq2::results(dds,contrast=c("dex","trt","untrt"),alpha=.05))
write.csv(data.frame(gene=rownames(res),res,check.names=FALSE),"data/DESeq2.csv",row.names=FALSE)
design <- model.matrix(~cell+dex,meta)
coef <- match("dextrt",colnames(design));stopifnot(!is.na(coef))
y <- edgeR::calcNormFactors(edgeR::DGEList(cts))
v <- limma::voom(y,design,plot=FALSE)
fit <- limma::eBayes(limma::lmFit(v,design))
l <- limma::topTable(fit,coef=coef,number=Inf,sort.by="none")
write.csv(data.frame(gene=rownames(l),l),"data/limma.csv",row.names=FALSE)
y <- edgeR::estimateDisp(y,design)
fit <- edgeR::glmQLFit(y,design)
e <- edgeR::topTags(edgeR::glmQLFTest(fit,coef=coef),n=Inf,sort.by="none")$table
write.csv(data.frame(gene=rownames(e),e),"data/edgeR.csv",row.names=FALSE)
writeLines(capture.output(sessionInfo()),"data/analysis_session.txt")
cat("Actual airway genes:",nrow(cts),"samples:",ncol(cts),"\n")
