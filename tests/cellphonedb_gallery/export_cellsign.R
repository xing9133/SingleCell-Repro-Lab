# Export fixed public V5 means and CellSign tables without running CPDB.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
env <- new.env(parent=emptyenv())
load(args[1],envir=env)
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
for (name in c("means_v5","cellsign_v5")) {
  d <- get(name,envir=env)
  stopifnot(is.data.frame(d),all(c("id_cp_interaction","interacting_pair")%in%names(d)))
  cat(name,dim(d),"\n")
  write.table(d,file.path(args[2],paste0(name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}
