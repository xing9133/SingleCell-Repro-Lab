# CI-only source-data acceptance; not a visual quality or paper-reproduction test.
out <- "results/visualization"
input <- "results/v5"
d <- read.csv(file.path(out, "plot_data.csv"))
original <- read.csv(file.path(input, "06_marker_dotplot_data.csv"))
key <- paste(d$gene, d$cluster, sep = "\t")
oldkey <- paste(original$features.plot, original$id, sep = "\t")
idx <- match(key, oldkey)
stopifnot(!anyNA(idx), !anyDuplicated(key), nrow(d) == nrow(original),
          isTRUE(all.equal(d$scaled, original$avg.exp.scaled[idx])),
          isTRUE(all.equal(d$pct, original$pct.exp[idx])))
counts <- read.csv(file.path(out, "cluster_counts.csv"))
cells <- read.csv(file.path(out, "umap_plot_data.csv"))
raw_cells <- read.csv(file.path(input, "05_UMAP_coordinates.csv"))
stopifnot(nrow(cells) == nrow(raw_cells), sum(counts$n_cells) == nrow(cells),
          setequal(cells$cell_id, raw_cells$cell_id),
          all(counts$n_cells == as.integer(table(factor(cells$cluster, levels = counts$cluster)))))
z <- as.matrix(read.csv(file.path(out, "heatmap_scaled.csv"), row.names = 1, check.names = FALSE))
pct <- as.matrix(read.csv(file.path(out, "heatmap_pct.csv"), row.names = 1, check.names = FALSE))
ij <- cbind(match(d$gene, rownames(z)), match(as.character(d$cluster), colnames(z)))
stopifnot(identical(dimnames(z), dimnames(pct)), !anyNA(ij),
          isTRUE(all.equal(unname(z[ij]), d$scaled)),
          isTRUE(all.equal(unname(pct[ij]), d$pct)))
pdfs <- c("Figure_A_Annotated_Dual_Heatmap.pdf", "Figure_B_Custom_Bubble_Matrix.pdf",
          "Figure_C_Combined_Atlas.pdf")
for (name in pdfs) {
  path <- file.path(out, name)
  stopifnot(file.exists(path), file.info(path)$size > 1000,
            rawToChar(readBin(path, "raw", n = 4)) == "%PDF")
}
cat("PASS: 3 PDFs, source data match, cell counts and matrix alignment.\n")
