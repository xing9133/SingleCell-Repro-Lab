# CI only: author-documented split labels Experiment_celltype, from fixed public output.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
env <- new.env(parent=emptyenv())
load(args[1],envir=env)
m <- get("means",envir=env)
e <- get("pvals",envir=env)
stopifnot(is.data.frame(m),is.data.frame(e),setequal(m$id_cp_interaction,e$id_cp_interaction))
cols <- intersect(grep("|",names(m),fixed=TRUE,value=TRUE),grep("|",names(e),fixed=TRUE,value=TRUE))
spl <- strsplit(cols,"|",fixed=TRUE)
stopifnot(all(lengths(spl)==2))
left <- vapply(spl,"[","",1); right <- vapply(spl,"[","",2)
stopifnot(all(grepl("_",left)),all(grepl("_",right)))
g1 <- sub("_.*","",left);g2 <- sub("_.*","",right)
pair <- paste(sub("^[^_]+_","",left),sub("^[^_]+_","",right),sep="|")
map <- data.frame(column=cols,group=g1,pair=pair,stringsAsFactors=FALSE)
map <- map[g1==g2,]
stopifnot(!anyDuplicated(map[,c("group","pair")]))
groups <- sort(unique(map$group))
stopifnot(length(groups)>=2)
# choose two actual Experiment labels with largest shared pair universe (not by significance).
comb <- combn(groups,2,simplify=FALSE)
n <- vapply(comb,function(x) length(intersect(map$pair[map$group==x[1]],map$pair[map$group==x[2]])),integer(1))
selected <- comb[[which.max(n)]]
stopifnot(max(n)>0)
cat("Selected original Experiment labels:",paste(selected,collapse=" | "),"; shared pairs:",max(n),"\n")
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
manifest <- data.frame(group=selected,means=paste0("means_",1:2,".tsv"),evidence=paste0("pvals_",1:2,".tsv"))
for(i in seq_along(selected)) {
  sub <- map[map$group==selected[i],]
  mm <- m[,c("id_cp_interaction","interacting_pair",sub$column)]
  pp <- e[,c("id_cp_interaction","interacting_pair",sub$column)]
  names(mm)[-(1:2)] <- names(pp)[-(1:2)] <- sub$pair
  write.table(mm,file.path(args[2],manifest$means[i]),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
  write.table(pp,file.path(args[2],manifest$evidence[i]),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}
write.csv(manifest,file.path(args[2],"manifest.csv"),row.names=FALSE)
write.csv(map[map$group %in% selected,],file.path(args[2],"actual_pair_mapping.csv"),row.names=FALSE)
