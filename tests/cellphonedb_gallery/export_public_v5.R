# Extract the PUBLIC ktplots vignette tables from the fixed RData file; no SCE analysis.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
env <- new.env(parent=emptyenv())
load(args[1],envir=env)
dir.create(args[2],showWarnings=FALSE,recursive=TRUE)
for (name in c("means_v5","relevant_interactions_v5","interaction_scores_v5")) {
  stopifnot(exists(name,envir=env,inherits=FALSE))
  d <- get(name,envir=env)
  stopifnot(is.data.frame(d),all(c("id_cp_interaction","interacting_pair")%in%names(d)))
  cat(name,dim(d),"\n")
  write.table(d,file.path(args[2],paste0(name,".tsv")),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
