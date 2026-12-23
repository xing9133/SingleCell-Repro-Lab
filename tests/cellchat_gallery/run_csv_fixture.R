# L1 合成通讯表，仅用于绘图与计算验收，非生物学结果
set.seed(42)
dir.create("data/cellchat_csv_fixture",recursive=TRUE,showWarnings=FALSE)
groups <- c("Microglia","Astrocytes","Neurons","Endothelial")
d <- expand.grid(source=groups,target=groups,interaction_name=c("Demo_LR1","Demo_LR2","Demo_LR3","Demo_LR4","Demo_LR5","Demo_LR6"),stringsAsFactors=FALSE)
d$pathway_name <- rep(c("CCL","CCL","CXCL","CXCL","SPP1","SPP1"),each=length(groups)^2)
d$prob <- runif(nrow(d),.001,.1)
d$pval <- sample(c(.001,.01,.2),nrow(d),replace=TRUE)
d$pval[d$source=="Microglia"|d$target=="Microglia"] <- .01
a <- d
b <- d
b$prob <- b$prob*runif(nrow(b),.5,1.5)
b$pval <- sample(c(.001,.01,.2),nrow(b),replace=TRUE)
write.csv(a,"data/cellchat_csv_fixture/a.csv",row.names=FALSE)
write.csv(b,"data/cellchat_csv_fixture/b.csv",row.names=FALSE)
run <- function(script,params) {
 lines <- readLines(script,warn=FALSE)
 for(n in names(params)) {
  idx <- grep(paste0("^",n," <- "),lines)
  stopifnot(length(idx)==1)
  lines[idx] <- paste(n,"<-",paste(deparse(params[[n]]),collapse=""))
 }
 f <- tempfile(fileext=".R")
 on.exit(unlink(f))
 writeLines(lines,f)
 stopifnot(system2(file.path(R.home("bin"),"Rscript"),shQuote(f))==0)
}
base <- "gallery/CellChat/"
scripts <- c("LigandReceptor_gallery.R","Chord_gallery.R","Pathway_heatmap_gallery.R","Role_scatter_gallery.R")
for(s in scripts) run(paste0(base,s),list(input="data/cellchat_csv_fixture/a.csv"))
run(paste0(base,"Condition_comparison_gallery.R"),list(inputs=c(Synthetic_A="data/cellchat_csv_fixture/a.csv",Synthetic_B="data/cellchat_csv_fixture/b.csv")))
counts <- c(lr=7,chord=5,heatmap=6,scatter=5,comparison=7)
for(n in names(counts)) {
 p <- paste0("results/cellchat_",n,"_gallery")
 for(ext in c("pdf","png")) {
  f <- list.files(p,pattern=paste0("[.]",ext,"$"),full.names=TRUE)
  stopifnot(length(f)==counts[[n]],all(file.info(f)$size>1000))
 }
 writeLines("SYNTHETIC FIXTURE - NOT BIOLOGICAL RESULTS",file.path(p,"TEST_NOTICE.txt"))
}
readmat <- function(p) as.matrix(read.csv(p,row.names=1,check.names=FALSE))
p <- "results/cellchat_heatmap_gallery/"
a <- readmat(paste0(p,"source_a.csv")); b <- readmat(paste0(p,"source_b.csv"))
stopifnot(isTRUE(all.equal(rowSums(a),rowSums(b))))
r <- read.csv("results/cellchat_scatter_gallery/source_roles.csv")
stopifnot(isTRUE(all.equal(sum(r$outgoing),sum(r$incoming))))
x <- read.csv("results/cellchat_comparison_gallery/source_comparison.csv")
stopifnot(all(abs(x$delta-(x$B-x$A))<1e-9))
message("L1: 30 CSV-based layouts passed output and selected numerical checks.")
