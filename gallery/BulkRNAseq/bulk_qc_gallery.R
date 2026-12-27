# Stage 3.14.2: 已有标准化表达矩阵直接绘图，不重新归一化。
suppressPackageStartupMessages({library(ggplot2);library(ggrepel)})
bulk_qc_gallery <- function(expression_csv, metadata_csv, out,
                            scale_label, top_n=50, genes=NULL,
                            group_order=NULL, palette=NULL) {
  # 1. 输入：第一列 gene；其余列为样本。metadata: sample, group，可选 batch。
  x <- read.csv(expression_csv,check.names=FALSE,stringsAsFactors=FALSE)
  m <- read.csv(metadata_csv,check.names=FALSE,stringsAsFactors=FALSE)
  stopifnot(names(x)[1]=="gene",all(c("sample","group")%in%names(m)),
    !anyDuplicated(names(x)),!anyDuplicated(x$gene),!anyNA(x$gene),
    !anyDuplicated(m$sample),!anyNA(m$sample),!anyNA(m$group),
    all(nzchar(x$gene)),all(nzchar(m$group)),all(nzchar(m$sample)),
    setequal(names(x)[-1],m$sample),nrow(m)>=3,nrow(x)>=3,
    all(vapply(x[-1],is.numeric,logical(1))),
    length(scale_label)==1,nzchar(scale_label),top_n>=2,top_n<=200)
  a <- as.matrix(x[-1]);rownames(a)<-x$gene
  a <- a[,m$sample,drop=FALSE]
  stopifnot(all(is.finite(a)))
  if(is.null(group_order)) group_order <- unique(m$group)
  stopifnot(!anyDuplicated(group_order),setequal(group_order,m$group))
  m$group <- factor(m$group,levels=group_order)
  if(is.null(palette)) palette <- setNames(hcl.colors(length(group_order),"Dark 3"),group_order)
  stopifnot(all(group_order%in%names(palette)))
  if(dir.exists(out)&&length(list.files(out,all.files=TRUE,no..=TRUE))) stop("Choose a new or empty output directory")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  # 2. PCA：所有非恒定基因，中心化、不按基因缩放；不对样本重新标准化。
  vv <- apply(a,1,var);valid <- is.finite(vv)&vv>0
  stopifnot(sum(valid)>=3)
  fit <- prcomp(t(a[valid,,drop=FALSE]),center=TRUE,scale.=FALSE)
  if(length(fit$sdev)<2 || fit$sdev[2]<=sqrt(.Machine$double.eps)*fit$sdev[1]) stop("PCA has fewer than two informative components")
  pct <- 100*fit$sdev^2/sum(fit$sdev^2)
  pc <- cbind(m,as.data.frame(fit$x))
  write.csv(pc,file.path(out,"PCA_scores.csv"),row.names=FALSE)
  write.csv(data.frame(PC=seq_along(pct),variance_pct=pct),file.path(out,"PCA_variance.csv"),row.names=FALSE)
  foot <- paste("Input:",scale_label,"|",nrow(a),"genes;",ncol(a),"samples")
  theme0 <- theme_classic(base_size=11)+theme(plot.title=element_text(face="bold"),
    plot.caption=element_text(size=8,hjust=0),legend.position="right")
  save <- function(p,name,w=7,h=5.5,heat=FALSE) {
    p <- p+theme0+labs(caption=foot)
    if(name=="Q05_distribution") p<-p+theme(axis.text.x=element_text(angle=45,hjust=1))
    if(name=="Q07_gene_heatmap") p<-p+theme(axis.text.y=element_text(size=7))
    if(heat) p<-p+theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.x=element_text(angle=45,hjust=1))
    ggsave(file.path(out,paste0(name,".pdf")),p,width=w,height=h,device=grDevices::cairo_pdf,bg="white")
    ggsave(file.path(out,paste0(name,".png")),p,width=w,height=h,dpi=300,bg="white")
  }
  # Q01 带样本标签 PCA；Q02 碎石图。
  save(ggplot(pc,aes(PC1,PC2,colour=group))+geom_point(size=3.5)+
    geom_text_repel(aes(label=sample),seed=42,max.overlaps=Inf,size=3,show.legend=FALSE)+
    scale_colour_manual(values=palette)+labs(title="Sample PCA",x=sprintf("PC1 (%.1f%%)",pct[1]),y=sprintf("PC2 (%.1f%%)",pct[2])),"Q01_PCA")
  k<-seq_len(min(10,length(pct)))
  save(ggplot(data.frame(pc=k,pct=pct[k]),aes(pc,pct))+geom_col(fill="#467B9B",width=.7)+
    geom_point(size=2)+geom_line()+scale_x_continuous(breaks=k)+
    labs(title="Explained variance",x="Principal component",y="Variance (%)"),"Q02_scree")
  # Q03 Pearson 相关性与 Q04 欧氏距离：所有输入基因，共用样本顺序。
  cc<-cor(a);dd<-as.matrix(dist(t(a)))
  if(any(!is.finite(cc))) stop("Undefined sample correlations; check constant sample profiles")
  hc<-hclust(as.dist(dd),method="complete")
  ord<-hc$labels[hc$order]
  write.csv(cc,file.path(out,"sample_Pearson.csv"))
  write.csv(dd,file.path(out,"sample_Euclidean.csv"))
  write.csv(data.frame(sample=ord),file.path(out,"sample_order.csv"),row.names=FALSE)
  long <- function(z) {
    d<-as.data.frame(as.table(z),stringsAsFactors=FALSE);names(d)<-c("row","col","value")
    d
  }
  matrix_plot <- function(z,title,colour_scale) {
    d<-long(z);d$row<-factor(d$row,levels=rev(ord));d$col<-factor(d$col,levels=ord)
    ggplot(d,aes(col,row,fill=value))+geom_tile()+coord_equal()+colour_scale+
      labs(title=title,x=NULL,y=NULL)
  }
  save(matrix_plot(cc,"Sample Pearson correlation",scale_fill_gradient2(low="#3569A3",mid="white",high="#B94448",midpoint=0,limits=c(-1,1),name="Pearson r")),
       "Q03_correlation",7,6,TRUE)
  save(matrix_plot(dd,"Sample Euclidean distance",scale_fill_viridis_c(option="C",direction=-1,name="Distance")),
       "Q04_distance",7,6,TRUE)
  # Q05 输入表达分布；箱线统计用所有基因，不对原始 counts 作假 QC。
  dl<-long(a);names(dl)<-c("gene","sample","value")
  dl$sample<-factor(dl$sample,levels=m$sample)
  dl$group<-m$group[match(dl$sample,m$sample)]
  save(ggplot(dl,aes(sample,value,fill=group))+geom_boxplot(outlier.shape=NA,width=.65)+
     scale_fill_manual(values=palette)+labs(title="Expression distributions",subtitle="Boxplot outliers hidden; full data used",x=NULL,y=scale_label)+
     theme(axis.text.x=element_text(angle=45,hjust=1)),"Q05_distribution",max(7,.45*ncol(a)+3),5.5)
  # Q06 样本聚类树：直接绘制原生 hclust。
  for(ext in c("pdf","png")){
    f<-file.path(out,paste0("Q06_dendrogram.",ext))
    if(ext=="pdf") grDevices::cairo_pdf(f,width=7,height=5.5) else png(f,width=7,height=5.5,units="in",res=300)
    par(mar=c(7,4,3,1));plot(hc,main="Sample clustering",sub="",xlab="",ylab="Euclidean distance",hang=-1)
    mtext("Complete linkage",side=3,line=.2,cex=.8);dev.off()
  }
  # Q07 基因热图：指定基因优先，否则按方差选择；行 Z-score。
  ids<-if(is.null(genes)) head(names(sort(vv[valid],decreasing=TRUE)),top_n) else genes
  stopifnot(length(ids)>=2,!anyDuplicated(ids),all(ids%in%rownames(a)),all(valid[match(ids,rownames(a))]))
  z<-t(scale(t(a[ids,,drop=FALSE])))
  ro<-hclust(dist(z),method="complete")$order
  z<-z[ro,ord,drop=FALSE]
  write.csv(z,file.path(out,"heatmap_row_z.csv"))
  hd<-long(z);hd$row<-factor(hd$row,levels=rev(rownames(z)));hd$col<-factor(hd$col,levels=ord)
  hd$group<-m$group[match(hd$col,m$sample)]
  # 样本名包含组别，避免依赖色条猜测分组。
  labsx<-setNames(paste0(ord,"\n",m$group[match(ord,m$sample)]),ord)
  lim<-max(abs(z))
  save(ggplot(hd,aes(col,row,fill=value))+geom_tile()+
    scale_fill_gradient2(low="#3569A3",mid="white",high="#B94448",midpoint=0,limits=c(-lim,lim),name="Row Z")+
    scale_x_discrete(labels=labsx)+labs(title="Expression heatmap",subtitle=if(is.null(genes)) "Highest-variance genes; row Z-score" else "Selected genes; row Z-score",x=NULL,y=NULL)+
    theme(axis.text.y=element_text(size=7)),"Q07_gene_heatmap",max(7,.45*ncol(a)+3),max(5.5,.17*nrow(z)+2.5),TRUE)
  writeLines(c(foot,"PCA: centered, unscaled genes; nonconstant only","Distances: Euclidean, all genes","Heatmap: row Z-score, complete linkage",paste("expression_md5",tools::md5sum(expression_csv)),paste("metadata_md5",tools::md5sum(metadata_csv))),file.path(out,"parameters.txt"))
  writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
  invisible(list(pca=fit,correlation=cc,distance=dd,z=z))
}
if(sys.nframe()==0L){
  a<-commandArgs(trailingOnly=TRUE)
  if(length(a)!=4) stop("Rscript bulk_qc_gallery.R expression.csv metadata.csv output scale_label")
  bulk_qc_gallery(a[1],a[2],a[3],a[4])
}
