# 工程验收：检查实际输出和中间对象一致性，不判断生物学复现。
library(Seurat)
root <- "results/v4"
raw <- readRDS(file.path(root, "01_raw.rds"))
qc <- readRDS(file.path(root, "02_qc.rds"))
d <- readRDS(file.path(root, "03_doublet_annotated.rds"))
s <- readRDS(file.path(root, "03_singlets.rds"))
cl <- readRDS(file.path(root, "04_clustered.rds"))
stopifnot(ncol(raw) == 2700L, ncol(qc) > 0, all(colnames(qc) %in% colnames(raw)),
          identical(colnames(qc), colnames(d)),
          all(is.finite(d$doublet_score)),
          setequal(colnames(s), colnames(d)[d$doublet_class == "singlet"]),
          identical(colnames(s), colnames(cl)),
          nrow(Embeddings(cl, "umap")) == ncol(cl),
          all(is.finite(Embeddings(cl, "umap"))),
          length(unique(cl$seurat_clusters)) >= 2)
markers <- read.csv(file.path(root, "06_cluster_markers.csv"))
scores <- read.csv(file.path(root, "03_doublet_scores.csv"))
stopifnot(nrow(markers) > 0, nrow(scores) == ncol(qc), !anyDuplicated(scores$cell_id),
          setequal(scores$cell_id, colnames(qc)),
          all(c("cluster", "gene", "avg_log2FC") %in% names(markers)))
pdfs <- c("02_QC_before.pdf", "02_QC_after.pdf", "03_doublet_scores.pdf", "05_PCA_elbow.pdf",
          "05_UMAP_cluster.pdf", "05_UMAP_capture.pdf", "06_marker_dotplot.pdf")
stopifnot(all(file.exists(file.path(root,pdfs))), all(file.info(file.path(root,pdfs))$size > 0))
report <- data.frame(raw_cells = ncol(raw), qc_cells = ncol(qc),
                     doublet_calls = sum(d$doublet_class == "doublet"),
                     singlets = ncol(s), clusters = length(unique(cl$seurat_clusters)),
                     marker_rows = nrow(markers))
print(report)
write.csv(report, file.path(root, "test_report.csv"), row.names = FALSE)
