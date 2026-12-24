# Existing objects only. Edit the parameters and run in your own R environment.
# Source: scMetabolism, UCell/Seurat metadata, AUCell result or GSVA matrix.
library(Seurat)
input_rds <- "seurat_object.rds"
output_dir <- "pathway_tables"
source_mode <- "scmetabolism" # "metadata", "aucell", or "gsva"
method_label <- "scMetabolism-AUCell" # record actual scoring method and gene-set resource separately
separate_score_rds <- NULL # AUCell result or GSVA matrix/SummarizedExperiment
score_columns <- c("Glycolysis_UCell", "TCA_UCell") # exact existing metadata columns
celltype_column <- "cell_type"
sample_column <- NULL
condition_column <- NULL
donor_column <- NULL
reduction_name <- "umap"
gsva_orientation <- "pathway_by_cell" # explicitly choose; do not assume bulk sample scores are cell-level
gsva_assay <- NULL # explicit assay name if a SummarizedExperiment
obj <- readRDS(input_rds)
meta <- obj@meta.data
ids <- rownames(meta)
stopifnot(!anyDuplicated(ids), celltype_column %in% colnames(meta))
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
if(length(list.files(output_dir))) stop("Choose an empty output directory")

if(source_mode=="scmetabolism") {
  # Official scMetabolism stores pathway x cell in METABOLISM$score.
  if(!"METABOLISM" %in% names(obj@assays)) stop("METABOLISM assay missing")
  x <- obj@assays$METABOLISM$score
  if(is.null(x)) stop("METABOLISM score missing; export the original score matrix")
  x <- t(as.matrix(x))
} else if(source_mode=="metadata") {
  stopifnot(length(score_columns)>0,all(score_columns %in% colnames(meta)))
  x <- as.matrix(meta[,score_columns,drop=FALSE])
} else if(source_mode=="aucell") {
  stopifnot(!is.null(separate_score_rds))
  x <- t(as.matrix(AUCell::getAUC(readRDS(separate_score_rds))))
} else if(source_mode=="gsva") {
  stopifnot(!is.null(separate_score_rds))
  a <- readRDS(separate_score_rds)
  if(inherits(a,"SummarizedExperiment")) {
    stopifnot(!is.null(gsva_assay),gsva_assay %in% SummarizedExperiment::assayNames(a))
    a <- SummarizedExperiment::assay(a,gsva_assay)
  }
  x <- as.matrix(a)
  if(gsva_orientation=="pathway_by_cell") x <- t(x)
  else if(gsva_orientation!="cell_by_pathway") stop("Invalid GSVA orientation")
} else stop("Unknown source_mode")
stopifnot(is.numeric(x),all(is.finite(x)),!is.null(colnames(x)),
          !anyDuplicated(colnames(x)),!anyDuplicated(rownames(x)),
          setequal(rownames(x),ids))
x <- x[ids,,drop=FALSE]
write.csv(data.frame(cell_id=ids,x,check.names=FALSE),file.path(output_dir,"scores.csv"),row.names=FALSE)
out <- data.frame(cell_id=ids,celltype=meta[[celltype_column]])
if(reduction_name %in% Reductions(obj)) {
  xy <- Embeddings(obj,reduction=reduction_name)
  stopifnot(all(ids %in% rownames(xy)))
  out$x <- xy[ids,1]; out$y <- xy[ids,2]
}
if(xor(is.null(sample_column),is.null(condition_column))) stop("Supply both sample and condition or neither")
if(!is.null(sample_column)) {
  stopifnot(all(c(sample_column,condition_column) %in% colnames(meta)))
  out$sample <- meta[[sample_column]]; out$condition <- meta[[condition_column]]
}
if(!is.null(donor_column)) {
  stopifnot(donor_column %in% colnames(meta)); out$donor <- meta[[donor_column]]
}
write.csv(out,file.path(output_dir,"metadata.csv"),row.names=FALSE)
writeLines(c(paste("Source:",source_mode),paste("Method:",method_label),
             paste("Score RDS:",separate_score_rds),capture.output(sessionInfo())),
           file.path(output_dir,"export_provenance.txt"))
