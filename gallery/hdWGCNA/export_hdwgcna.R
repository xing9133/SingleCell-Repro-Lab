# Native adapter for an existing hdWGCNA Seurat object. Run in your existing R environment.
# Edit these parameters; do not install or upgrade packages in this script.
library(Seurat)
library(hdWGCNA)

input_rds <- "hdWGCNA_object.rds"
output_dir <- "hdwgcna_tables"
wgcna_name <- "tutorial"
harmonized <- FALSE # explicitly choose MEs or hMEs; never pool the two
celltype_column <- "cell_type"
reduction_name <- "umap"
sample_column <- NULL # e.g. "donor"; optional
condition_column <- NULL
export_power <- TRUE # FALSE if TestSoftPowers has not been run
export_tom <- FALSE # can load a very large dense TOM; only enable when needed
top_hubs <- 8

obj <- readRDS(input_rds)
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
if (length(list.files(output_dir))) stop("Choose an empty output directory")

# 1. Module assignments and signed on-module kME.
modules <- GetModules(obj, wgcna_name=wgcna_name)
modules <- modules[!as.character(modules$module) %in% c("grey","gray","0"),]
stopifnot(all(c("gene_name","module","color") %in% names(modules)))
kme_cols <- paste0("kME_", as.character(modules$module))
stopifnot(all(kme_cols %in% names(modules)))
kme <- vapply(seq_len(nrow(modules)), function(i) as.numeric(modules[[kme_cols[i]]][i]), numeric(1))
m <- data.frame(gene=modules$gene_name,module=as.character(modules$module),color=apply(col2rgb(as.character(modules$color)),2,function(x) rgb(x[1],x[2],x[3],maxColorValue=255)),kME=kme)
stopifnot(!anyDuplicated(m$gene), all(is.finite(m$kME)))
write.csv(m,file.path(output_dir,"modules.csv"),row.names=FALSE)

# 2. Existing eigengenes and metadata aligned by cell IDs.
me <- as.data.frame(GetMEs(obj,harmonized=harmonized,wgcna_name=wgcna_name))
mods <- unique(m$module)
stopifnot(all(mods %in% colnames(me)), !anyDuplicated(rownames(me)))
me <- me[,mods,drop=FALSE]
ids <- rownames(me)
stopifnot(all(ids %in% rownames(obj@meta.data)))
write.csv(data.frame(cell_id=ids,me,check.names=FALSE),file.path(output_dir,"eigengenes.csv"),row.names=FALSE)
meta <- obj@meta.data[ids,,drop=FALSE]
stopifnot(celltype_column %in% colnames(meta))
out_meta <- data.frame(cell_id=ids,celltype=meta[[celltype_column]])
if (reduction_name %in% Reductions(obj)) {
  embedding <- Embeddings(obj,reduction=reduction_name)
  stopifnot(all(ids %in% rownames(embedding)))
  out_meta$x <- embedding[ids,1]; out_meta$y <- embedding[ids,2]
}
if (!is.null(sample_column) && !is.null(condition_column)) {
  stopifnot(all(c(sample_column,condition_column) %in% colnames(meta)))
  out_meta$sample <- meta[[sample_column]]; out_meta$condition <- meta[[condition_column]]
}
write.csv(out_meta,file.path(output_dir,"metadata.csv"),row.names=FALSE)

# 3. Existing soft-threshold diagnostics.
# Skip explicitly if TestSoftPowers has not been performed; do not recompute.
if (export_power) {
  power <- GetPowerTable(obj,wgcna_name=wgcna_name)
  stopifnot(!is.null(power))
  stopifnot(all(c("Power","SFT.R.sq","slope","mean.k.") %in% names(power)))
  write.csv(data.frame(power=power$Power,signed_R2=-sign(power$slope)*power$SFT.R.sq,
                       mean_k=power$mean.k.),file.path(output_dir,"soft_power.csv"),row.names=FALSE)
}

# 4. Optional existing TOM: export only hub-hub within-module pairs.
# Explicit row/column gene IDs required. No positional guessing or correlation-as-TOM.
if (export_tom) {
  tom <- GetTOM(obj,wgcna_name=wgcna_name)
  stopifnot(is.matrix(tom), !is.null(rownames(tom)), !is.null(colnames(tom)))
  h <- do.call(rbind,lapply(split(m,m$module),function(x) head(x[order(-x$kME,x$gene),],top_hubs)))
  stopifnot(all(h$gene %in% rownames(tom)), all(h$gene %in% colnames(tom)))
  pairs <- lapply(split(h$gene,h$module),function(g) {
    if(length(g)<2) return(NULL)
    pair <- t(combn(g,2))
    data.frame(gene1=pair[,1],gene2=pair[,2],TOM=tom[cbind(match(pair[,1],rownames(tom)),match(pair[,2],colnames(tom)))])
  })
  write.csv(do.call(rbind,pairs),file.path(output_dir,"edges.csv"),row.names=FALSE)
  rm(tom)
}
writeLines(c(paste("wgcna_name:",wgcna_name),paste("harmonized:",harmonized),capture.output(sessionInfo())),
           file.path(output_dir,"export_provenance.txt"))
