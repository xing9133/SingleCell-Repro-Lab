# Published E14.5 SCENIC tutorial files; no re-inference.
raw_auc <- readRDS("data/regulonAUC_subset.Rds")
auc <- if (isS4(raw_auc)) as.matrix(AUCell::getAUC(raw_auc)) else as.matrix(raw_auc)
meta <- as.data.frame(readRDS("data/metadata_sub.Rds"))
stopifnot(!anyDuplicated(rownames(meta)), "cell_type" %in% names(meta))
ids <- rownames(meta)
if (setequal(colnames(auc), ids)) {
  auc <- t(auc)
} else {
  stopifnot(setequal(rownames(auc), ids))
}
auc <- auc[ids, , drop=FALSE]
stopifnot(all(is.finite(auc)), all(auc >= 0), all(auc <= 1))
write.csv(data.frame(cell_id=ids, auc, check.names=FALSE), "data/auc.csv", row.names=FALSE)
write.csv(data.frame(cell_id=ids, celltype=meta$cell_type), "data/meta.csv", row.names=FALSE)
cat("Actual data:", nrow(auc), "cells,", ncol(auc), "regulons\n")
print(table(meta$cell_type))
