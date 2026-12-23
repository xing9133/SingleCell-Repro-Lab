# 公开 PBMC3k 验收：利用最终对象和完整逐细胞审计表，避免中间 RDS。
library(Seurat)
root <- "results/v4"
qc <- read.csv(file.path(root,"02_QC_cells.csv"))
scores <- read.csv(file.path(root,"03_doublet_scores.csv"))
removed <- read.csv(file.path(root,"04_removed_doublets.csv"))
cl <- readRDS(file.path(root,"seurat_final.rds"))
report <- read.csv(file.path(root,"analysis_summary.csv"))
stopifnot(nrow(qc) == 2700L, !anyDuplicated(qc$cell_id),
          nrow(scores) == sum(qc$keep), !anyDuplicated(scores$cell_id),
          setequal(scores$cell_id, qc$cell_id[qc$keep]),
          all(is.finite(scores$doublet_score)),
          all(scores$doublet_class %in% c("singlet","doublet")),
          setequal(removed$cell_id, scores$cell_id[scores$doublet_class == "doublet"]),
          setequal(colnames(cl), scores$cell_id[scores$doublet_class == "singlet"]),
          nrow(Embeddings(cl,"umap")) == ncol(cl),
          all(is.finite(Embeddings(cl,"umap"))),
          length(unique(cl$seurat_clusters)) >= 2)
markers <- read.csv(file.path(root,"06_cluster_markers.csv"))
stopifnot(nrow(markers)>0, all(c("cluster","gene","avg_log2FC") %in% names(markers)),
          report$raw_cells == nrow(qc), report$qc_cells == nrow(scores),
          report$doublet_calls == nrow(removed), report$singlets == ncol(cl),
          report$marker_rows == nrow(markers))
pdfs <- c("02_QC_before.pdf","02_QC_after.pdf","03_doublet_scores.pdf","05_PCA_elbow.pdf",
          "05_UMAP_cluster.pdf","05_UMAP_capture.pdf","06_marker_dotplot.pdf")
stopifnot(all(file.exists(file.path(root,pdfs))),all(file.info(file.path(root,pdfs))$size>0),
          identical(list.files(root,pattern="\\.rds$",ignore.case=TRUE),"seurat_final.rds"))
print(report)
write.csv(report,file.path(root,"test_report.csv"),row.names=FALSE)
