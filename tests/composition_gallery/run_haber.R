# Real public sample counts: Haber et al., 2017; scCODA official example.
# This file is for CI only.
raw <- read.csv("data/haber_counts.csv",check.names=FALSE)
stopifnot(nrow(raw)==10,ncol(raw)==9,!anyDuplicated(raw$Mouse))
mat <- as.matrix(raw[,-1])
rownames(mat) <- raw$Mouse
d <- as.data.frame(as.table(mat),stringsAsFactors=FALSE)
names(d) <- c("sample","celltype","count")
d$condition <- sub("_[0-9]+$","",d$sample)
stopifnot(length(unique(d$condition))==4)
write.csv(d,"data/haber_long.csv",row.names=FALSE)
# Format-equivalence test: repeat metadata rows according to actual counts.
# This does not generate new measurements or new biological samples.
m <- d[rep(seq_len(nrow(d)),d$count),c("sample","condition","celltype")]
write.csv(m,"data/haber_metadata_equivalent.csv",row.names=FALSE)
run <- function(mode,input,out) {
  s <- readLines("gallery/Composition/Composition_gallery.R")
  args <- list(input=input,input_mode=mode,out=out,reference="Control",
               condition_order=c("Control","H.poly.Day3","H.poly.Day10","Salm"))
  for(k in names(args)) {
    i <- grep(paste0("^",k," <- "),s)
    stopifnot(length(i)==1)
    s[i] <- paste(k,"<-",paste(deparse(args[[k]]),collapse=""))
  }
  f <- tempfile(fileext=".R")
  on.exit(unlink(f))
  writeLines(s,f)
  stopifnot(system2(file.path(R.home("bin"),"Rscript"),shQuote(f))==0)
}
run("counts","data/haber_long.csv","results/composition_gallery")
run("metadata","data/haber_metadata_equivalent.csv",temp <- tempfile("metadata-"))
a <- read.csv("results/composition_gallery/source_sample_proportions.csv")
b <- read.csv(file.path(temp,"source_sample_proportions.csv"))
stopifnot(isTRUE(all.equal(a,b)),sum(a$count)==sum(mat),nrow(a)==80)
stopifnot(all(abs(tapply(a$proportion,a$sample,sum)-1)<1e-10))
q <- read.csv("results/composition_gallery/source_condition_means.csv")
stopifnot(all(abs(tapply(q$proportion,q$condition,sum)-1)<1e-10))
check <- aggregate(proportion~condition+celltype,a,mean)
stopifnot(isTRUE(all.equal(q[c("condition","celltype","proportion")][order(q$condition,q$celltype),],
  check[order(check$condition,check$celltype),],check.attributes=FALSE)))
ref <- q[q$condition=="Control",]
dd <- read.csv("results/composition_gallery/source_reference_delta.csv")
stopifnot(all(abs(dd$delta_pp-100*(dd$proportion-ref$proportion[match(dd$celltype,ref$celltype)]))<1e-9))
for(ext in c("pdf","png")) {
  f <- list.files("results/composition_gallery",pattern=paste0("[.]",ext,"$"),full.names=TRUE)
  stopifnot(length(f)==7,all(file.info(f)$size>1000))
}
unlink(temp,recursive=TRUE)
writeLines(c("7 layouts rendered. Real public Haber sample counts; both CSV formats matched.",
  "Counts are captured cells, sample compositions are descriptive, no DA inference.",
  "Source: https://github.com/theislab/scCODA/blob/eb6da8b1d8d8427e7237ada546fe3462a2ae6b6d/sccoda/datasets/haber_counts.csv"),
  "results/composition_gallery/VALIDATION.txt")
