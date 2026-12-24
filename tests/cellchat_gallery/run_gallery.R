p <- read.csv("data/cellchat_gallery/parameters.csv")
# 在独立 R 进程替换脚本顶部参数；不修改仓库原始用户脚本
run <- function(file, replacements) {
 lines <- readLines(file,warn=FALSE)
 for(n in names(replacements)) {
  idx <- grep(paste0("^",n," <- "),lines)
  stopifnot(length(idx)==1)
  lines[idx] <- paste(n,"<-",paste(deparse(replacements[[n]]),collapse=""))
 }
 f <- tempfile(fileext=".R"); writeLines(lines,f)
 on.exit(unlink(f))
 code <- system2(file.path(R.home("bin"),"Rscript"),shQuote(f))
 if(code!=0) stop("Failed: ",file)
}
base <- "gallery/CellChat/"
# 测试层级布局参数：焦点+另一实际组，纯工程选择，不作生物学解释
suppressPackageStartupMessages(library(CellChat))
obj <- readRDS("results/cellchat_final.rds")
groups <- levels(obj@idents)
stopifnot(length(groups)>=4,p$focal %in% groups)
hierarchy <- c(p$focal,sort(setdiff(groups,p$focal))[1])
rm(obj)
for(s in c("Network_gallery.R","LigandReceptor_gallery.R","Chord_gallery.R","Pathway_heatmap_gallery.R","Role_scatter_gallery.R")) {
 a <- list(input="results/cellchat_final.rds",focal=p$focal)
 if(s=="LigandReceptor_gallery.R") a$pathways <- p$pathway else a$pathway <- p$pathway
 if(s=="Network_gallery.R") a$hierarchy_receivers <- hierarchy
 run(paste0(base,s),a)
}
run(paste0(base,"Condition_comparison_gallery.R"),list(inputs=c(Artificial_A="data/cellchat_gallery/split1.csv",Artificial_B="data/cellchat_gallery/split2.csv")))
Sys.setenv(CASE002_INPUT="data/cellchat_gallery",CASE002_OUTPUT="results/case002_v3",CASE002_MODE="rds",CASE002_FOCAL=p$focal,CASE002_FIXTURE="true")
file.copy("results/cellchat_final.rds","data/cellchat_gallery/subtypes_cellchat.rds",overwrite=TRUE)
stopifnot(system2(file.path(R.home("bin"),"Rscript"),"paper_cases/Case002_CellChat_Figure/Figure5_CellChat_Visualization.R")==0)
