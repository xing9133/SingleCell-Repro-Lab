library(airway)
library(DESeq2)
data(airway)
dds <- DESeqDataSet(airway,design=~cell+dex)
dds <- dds[rowSums(counts(dds))>=10,]
dds <- DESeq(dds,quiet=TRUE)
r <- as.data.frame(results(dds,contrast=c("dex","trt","untrt")))
v <- assay(varianceStabilizingTransformation(dds,blind=TRUE))
# 3 real genes selected for demonstration by adjusted P; not independent validation.
idx <- which(is.finite(r$padj) & is.finite(r$lfcSE) & is.finite(r$log2FoldChange))
genes <- rownames(r)[idx[order(r$padj[idx])][1:3]]
d <- do.call(rbind,lapply(genes,function(g) data.frame(
  study="GSE52778",gene=g,sample=colnames(v),group=as.character(dds$dex),
  expression=as.numeric(v[g,]),scale="DESeq2 VST",subject=as.character(dds$cell))))
e <- data.frame(study="GSE52778",gene=genes,log2FC=r[genes,"log2FoldChange"],
                lower=r[genes,"log2FoldChange"]-qnorm(.975)*r[genes,"lfcSE"],
                upper=r[genes,"log2FoldChange"]+qnorm(.975)*r[genes,"lfcSE"],
                method="DESeq2 Wald",contrast="trt vs untrt",interval="95% Wald CI")
dir.create("target_artifact",showWarnings=FALSE)
write.csv(d,"target_artifact/airway_expression.csv",row.names=FALSE)
write.csv(e,"target_artifact/airway_effect.csv",row.names=FALSE)
source("gallery/BulkRNAseq/bulk_target_gallery.R")
run <- function(d,e,folder) {
  ep <- tempfile(fileext=".csv"); xp <- tempfile(fileext=".csv")
  write.csv(d,xp,row.names=FALSE); if (!is.null(e)) write.csv(e,ep,row.names=FALSE)
  bulk_target_gallery(xp,folder,"untrt","trt",if(is.null(e)) NULL else ep)
}
check <- function(folder,d,e) {
  m <- read.csv(file.path(folder,"plot_manifest.csv"))
  stopifnot(nrow(m)==7,all(m$status=="written"),
            length(list.files(folder,pattern="\\.pdf$"))==7,
            length(list.files(folder,pattern="\\.png$"))==7)
  s <- read.csv(file.path(folder,"group_summary.csv"))
  for (i in seq_len(nrow(s))) {
    x <- d$expression[d$study==s$study[i] & d$gene==s$gene[i] & d$group==s$group[i]]
    stopifnot(length(x)==s$n[i],isTRUE(all.equal(unname(quantile(x,c(.25,.5,.75))),
                                    as.numeric(s[i,c("lower","median","upper")]))))
  }
  z <- read.csv(file.path(folder,"heatmap_source.csv"))
  for (b in split(z,z$panel)) {
    stopifnot(isTRUE(all.equal(b$z,as.numeric(scale(b$expression)))))
  }
  p <- read.csv(file.path(folder,"paired_difference.csv"))
  for (i in seq_len(nrow(p))) {
    x <- subset(d,study==p$study[i] & gene==p$gene[i] & subject==p$subject[i])
    stopifnot(nrow(x)==2,isTRUE(all.equal(p$difference[i],x$expression[x$group=="trt"]-x$expression[x$group=="untrt"])))
  }
  es <- read.csv(file.path(folder,"effect_source.csv"))
  stopifnot(isTRUE(all.equal(es[names(e)],e,check.attributes=FALSE)))
}
run(d,e,"target_artifact/real_airway")
check("target_artifact/real_airway",d,e)
# 人工数据：不同尺度、未配对的第二队列；不代表独立生物学验证。
fake <- d
fake$study <- "SYNTHETIC_ONLY"; fake$subject <- ""; fake$expression <- seq_len(nrow(fake))*.7
fake$scale <- "Synthetic units"
ef <- e; ef$study <- "SYNTHETIC_ONLY"; ef$log2FC <- -e$log2FC
ef$lower <- ef$log2FC-.5; ef$upper <- ef$log2FC+.5
run(rbind(d,fake),rbind(e,ef),"target_artifact/mixed_SYNTHETIC")
check("target_artifact/mixed_SYNTHETIC",rbind(d,fake),rbind(e,ef))
# 未配对、恒定组：明确跳过不适用图；不制造配对或区间。
small <- fake[fake$gene==genes[1],]; small$expression <- 2
m <- run(small,NULL,"target_artifact/constant_SYNTHETIC")
stopifnot(sum(m$status=="written")==3,all(is.na(read.csv("target_artifact/constant_SYNTHETIC/heatmap_source.csv")$z)))
bad <- d; bad$subject[1] <- ""
stopifnot(inherits(try(run(bad,e,tempfile()),silent=TRUE),"try-error"))
bad <- e; bad$contrast <- "untrt vs trt"
stopifnot(inherits(try(run(d,bad,tempfile()),silent=TRUE),"try-error"))
cat("PASS: real airway 7, mixed synthetic 7, constant 3, invalid pairs/contrast rejected.\n")
