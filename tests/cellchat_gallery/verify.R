counts <- c(network=6,lr=7,chord=5,heatmap=6,scatter=5,comparison=7)
for(n in names(counts)) {
 p <- paste0("results/cellchat_",n,"_gallery")
 for(ext in c("pdf","png")) {
  f <- list.files(p,pattern=paste0("[.]",ext,"$"),full.names=TRUE)
  stopifnot(length(f)==counts[[n]],all(file.info(f)$size>1000))
 }
}
readmat <- function(p) as.matrix(read.csv(p,row.names=1,check.names=FALSE))
base <- "results/cellchat_heatmap_gallery/"
a <- readmat(paste0(base,"source_a.csv")); b <- readmat(paste0(base,"source_b.csv"))
ar <- readmat(paste0(base,"source_ar.csv")); br <- readmat(paste0(base,"source_br.csv"))
stopifnot(isTRUE(all.equal(rowSums(a),rowSums(b))),all(ar>=0&ar<=1),all(br>=0&br<=1))
r <- read.csv("results/cellchat_scatter_gallery/source_roles.csv")
stopifnot(isTRUE(all.equal(sum(r$outgoing),sum(r$incoming))))
x <- read.csv("results/cellchat_comparison_gallery/source_comparison.csv")
stopifnot(all(abs(x$delta-(x$B-x$A))<1e-9))
t <- read.csv("results/cellchat_comparison_gallery/source_totals.csv")
stopifnot(isTRUE(all.equal(c(sum(x$A),sum(x$B)),t$strength)))
f <- list.files("results/case002_v3",pattern="[.]pdf$",recursive=TRUE,full.names=TRUE)
stopifnot(length(f)>=7,all(file.info(f)$size>1000))
writeLines(c("36 candidate layouts passed file checks; Case002 combined render present.","Real expression, artificial conditions and demo lineage grouping; not paper reproduction."),"data/cellchat_gallery/VALIDATION.txt")
