# Test only: actual Paul15 DPT/PAGA + official CytoTRACE2 pancreas result CSV.
m <- read.csv("data/trajectory_cells.csv",check.names=FALSE)
a <- read.csv("data/trajectory_expression.csv",check.names=FALSE)
genes <- setdiff(names(a),"cell_id")
stopifnot(nrow(m)==nrow(a),identical(m$cell_id,a$cell_id),length(genes)>=3)
run <- function(path,args) {
 s <- readLines(path)
 for(k in names(args)) {
  i <- grep(paste0("^",k," <- "),s)
  stopifnot(length(i)==1)
  s[i] <- paste(k,"<-",paste(deparse(args[[k]]),collapse=""))
 }
 f <- tempfile(fileext=".R"); on.exit(unlink(f))
 writeLines(s,f)
 stopifnot(system2(file.path(R.home("bin"),"Rscript"),shQuote(f))==0)
}
# Select fixed lexical first six labels for visual facet layout only; not based on outcome.
run("gallery/Trajectory/Pseudotime_gallery.R",list(
 genes=genes,graph="data/paga_edges.csv",graph_label="PAGA cluster links",graph_weight_col="PAGA_connectivity",graph_min_weight=.3,
 trend_mode="gam",
 embedding_label="UMAP / DPT (Paul15)",expression_label="log1p supplied debatched expression",
 facet_groups=head(sort(unique(m$celltype)),6)))
# Official published precomputed predictions (different dataset). No phenotype labels in CSV.
p <- read.csv("data/Vignette1_CytoTRACE2_results.csv",row.names=1,check.names=FALSE)
p$cell_id <- rownames(p)
stopifnot(nrow(p)>100,all(c("CytoTRACE2_Score","CytoTRACE2_Potency") %in% names(p)))
write.csv(p,"data/cytotrace2_predictions.csv",row.names=FALSE)
run("gallery/Trajectory/CytoTRACE2_gallery.R",list(input="data/cytotrace2_predictions.csv"))
out <- "results/trajectory_gallery"
for(ext in c("pdf","png")) {
 f <- list.files(out,pattern=paste0("[.]",ext,"$"),full.names=TRUE)
 stopifnot(length(f)==7,all(file.info(f)$size>1000))
}
cells <- read.csv(file.path(out,"source_cells.csv"))
stopifnot(identical(as.character(cells$cell_id),as.character(m$cell_id)),
 isTRUE(all.equal(cells$pseudotime,m$pseudotime)),sum(cells$ordered)==sum(is.finite(m$pseudotime)))
vals <- read.csv(file.path(out,"source_gene_cell_values.csv"))
stopifnot(nrow(vals)==sum(is.finite(m$pseudotime))*length(genes))
for(g in genes) {
 x <- vals[vals$gene==g,]
 stopifnot(isTRUE(all.equal(x$value,a[[g]][match(x$cell_id,a$cell_id)])))
}
b <- read.csv(file.path(out,"source_gene_bins.csv"))
z <- read.csv(file.path(out,"source_gene_heatmap.csv"))
stopifnot(all(b$n>=0),sum(b$n)==nrow(vals),all(is.na(b$mean[b$n<3])))
for(g in genes) {
 q <- z[z$gene==g & is.finite(z$z),]
 if(nrow(q)>1) stopifnot(abs(mean(q$z))<1e-9,abs(sd(q$z)-1)<1e-9)
}
edge <- read.csv(file.path(out,"source_graph_displayed.csv"))
stopifnot(nrow(edge)>0,all(edge$PAGA_connectivity>=.3))
trend <- read.csv(file.path(out,"source_gene_trend.csv"))
stopifnot(all(is.finite(trend$trend[trend$n>=3])),all(is.na(trend$trend[trend$n<3])))
q <- read.csv(file.path(out,"source_cytotrace2_scores.csv"))
stopifnot(identical(q$cell_id,rownames(p)),isTRUE(all.equal(q$score,p$CytoTRACE2_Score)),
 all(q$group=="All cells"))
file.copy("data/trajectory_provenance.txt",file.path(out,"trajectory_provenance.txt"),overwrite=TRUE)
writeLines(c("7 layouts passed output and selected numeric checks.",
 "T01–T06: actual Paul15 expression, Scanpy DPT and PAGA; not Monocle result.",
 "T07: CytoTRACE2 official pancreas prediction CSV, global score distribution, no phenotype claims.",
 "Datasets are separate and may not be combined as one biological Figure."),
 file.path(out,"VALIDATION.txt"))
