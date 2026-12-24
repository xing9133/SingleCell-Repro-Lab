# Bulk RNA-seq: 7 independent differential-expression layouts.
# 已有结果表直接绘图；不重新分析、不自动安装、不重算 P/FDR。
suppressPackageStartupMessages({library(ggplot2);library(ggrepel)})
bulk_de_gallery <- function(input, out, engine=c("DESeq2","limma","edgeR"),
                            contrast, gene_col="gene", labels=NULL,
                            alpha=.05, lfc_cut=1, cap=50, top_n=8,
                            down="#3478A5", up="#C84C45") {
  engine <- match.arg(engine)
  stopifnot(length(contrast)==1, nzchar(contrast), is.finite(alpha),
            alpha>0,alpha<1,is.finite(lfc_cut),lfc_cut>0,
            is.finite(cap),cap> -log10(alpha),top_n>=1,top_n<=15)
  # 1. 输入和字段：gene 是唯一基因 ID，symbol 可重复；不按 symbol 合并。
  x <- if(grepl("\\.csv$",input,ignore.case=TRUE)) read.csv(input,check.names=FALSE,stringsAsFactors=FALSE) else read.delim(input,check.names=FALSE,stringsAsFactors=FALSE)
  map <- switch(engine,DESeq2=c("log2FoldChange","pvalue","padj","baseMean"),
                limma=c("logFC","P.Value","adj.P.Val","AveExpr"),
                edgeR=c("logFC","PValue","FDR","logCPM"))
  stopifnot(!anyDuplicated(names(x)),all(c(gene_col,map[1:3])%in%names(x)))
  id <- as.character(x[[gene_col]])
  stopifnot(!anyNA(id),all(nzchar(trimws(id))),!anyDuplicated(id))
  for(k in intersect(map,names(x))) {
    if(!is.numeric(x[[k]])) stop("Non-numeric column: ",k)
    if(any(is.infinite(x[[k]]))) stop("Infinite values: ",k)
  }
  d <- data.frame(gene=id,log2FC=x[[map[1]]],p=x[[map[2]]],fdr=x[[map[3]]],
       abundance=if(map[4]%in%names(x)) x[[map[4]]] else NA_real_)
  stopifnot(all(is.na(d$p)|(d$p>=0 & d$p<=1)),
            all(is.na(d$fdr)|(d$fdr>=0 & d$fdr<=1)))
  if(engine=="DESeq2") stopifnot(all(is.na(d$abundance)|d$abundance>=0))
  d$symbol <- if("symbol"%in%names(x)) as.character(x$symbol) else id
  d$symbol[is.na(d$symbol)|!nzchar(d$symbol)] <- d$gene[is.na(d$symbol)|!nzchar(d$symbol)]
  du <- duplicated(d$symbol)|duplicated(d$symbol,fromLast=TRUE)
  d$symbol[du] <- paste0(d$symbol[du]," [",d$gene[du],"]")
  # 2. 统计编码：缺失 FDR 不等于不显著；0 只在绘图时截断。
  d$available <- is.finite(d$log2FC)&is.finite(d$fdr)
  d$status <- "Unknown"
  d$status[d$available] <- "Neither"
  sig <- d$available & d$fdr < alpha
  eff <- d$available & abs(d$log2FC)>=lfc_cut
  d$status[sig & !eff] <- "FDR only"
  d$status[eff & !sig] <- "FC only"
  d$status[sig & eff & d$log2FC>0] <- "Up"
  d$status[sig & eff & d$log2FC<0] <- "Down"
  d$y <- pmin(-log10(d$fdr),cap)
  d$clipped <- !is.na(d$fdr)&d$fdr<10^(-cap)
  d$abundance_plot <- if(engine=="DESeq2") log10(d$abundance+1) else d$abundance
  d$direction <- ifelse(d$status%in%c("Up","Down"),d$status,"Other tested")
  v <- d[d$available,]
  if(!nrow(v)) stop("No rows with finite fold change and FDR")
  if(!is.null(labels)) {
    if(anyDuplicated(labels)||!all(labels%in%d$gene)) stop("labels must be unique existing gene IDs")
    if(!all(labels%in%v$gene)) warning("Some requested genes have missing FDR/FC and cannot be plotted")
    lab <- v[v$gene%in%labels,]
  } else {
    pick <- function(s) head(s[order(s$fdr,-abs(s$log2FC),s$gene,method="radix"),],top_n)
    lab <- rbind(pick(v[v$status=="Up",]),pick(v[v$status=="Down",]))
  }
  d$label_selected <- d$gene%in%lab$gene
  # 3. 全部图单独保存。色彩、标签和阈值可调；不生成组图。
  if(dir.exists(out)&&length(list.files(out,all.files=TRUE,no..=TRUE))) stop("Choose a new or empty output directory")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  pal <- c("Down"=down,"Neither"="#B8BDC4","FC only"="#B9A06A","FDR only"="#8270AA","Up"=up)
  pal3 <- c("Down"=down,"Other tested"="#B8BDC4","Up"=up)
  nt <- table(factor(d$status,levels=c("Down","Up","Neither","FC only","FDR only","Unknown")))
  foot <- paste0(engine," | ",contrast," | FDR < ",alpha,", |log2FC| >= ",lfc_cut,
                 " | ",nt["Unknown"]," unavailable; ",sum(v$clipped)," capped at ",cap)
  base <- theme_classic(base_size=11)+theme(plot.title=element_text(face="bold",size=13),
       plot.subtitle=element_text(size=9),plot.caption=element_text(size=7,hjust=0),
       legend.position="top",legend.title=element_blank(),plot.margin=margin(8,12,8,8))
  write.csv(d,file.path(out,"DE_source.csv"),row.names=FALSE,na="")
  write.csv(data.frame(status=names(nt),n=as.integer(nt)),file.path(out,"DE_counts.csv"),row.names=FALSE)
  write.csv(lab,file.path(out,"DE_labels.csv"),row.names=FALSE)
  writeLines(c(paste("engine:",engine),paste("contrast:",contrast),paste("alpha:",alpha),
               paste("lfc_cut:",lfc_cut),paste("cap:",cap),paste("requested_labels:",paste(labels,collapse=",")),
               paste("input_md5:",tools::md5sum(input))),file.path(out,"parameters.txt"))
  writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
  save <- function(p,stem,w=7,h=5.4,caption=foot) {
    p <- p+base+labs(caption=caption)
    ggsave(file.path(out,paste0(stem,".pdf")),p,width=w,height=h,device=grDevices::cairo_pdf)
    ggsave(file.path(out,paste0(stem,".png")),p,width=w,height=h,dpi=300,bg="white")
  }
  volcano <- ggplot(v,aes(log2FC,y))+
    geom_vline(xintercept=c(-lfc_cut,lfc_cut),linetype=2,colour="#8A8F97",linewidth=.35)+
    geom_hline(yintercept=-log10(alpha),linetype=2,colour="#8A8F97",linewidth=.35)+
    labs(x=expression(log[2]~fold~change),y=expression(-log[10]~FDR))+
    scale_y_continuous(expand=expansion(mult=c(.02,.12)))
  repel <- function(dat) geom_text_repel(data=dat,aes(label=symbol),seed=2026,size=3,
      box.padding=.35,point.padding=.25,min.segment.length=0,max.overlaps=Inf,
      max.time=2,segment.colour="#777777",show.legend=FALSE)
  # V01 经典上下调火山图。
  save(volcano+geom_point(aes(colour=direction),size=1,alpha=.65)+scale_colour_manual(values=pal3)+
       labs(title="Differential expression",subtitle=paste("Down:",nt["Down"]," | Up:",nt["Up"])),
       "V01_classic")
  # V02 阈值四类（上下调再拆开），展示仅满足 FC 或 FDR 的基因。
  save(volcano+geom_point(aes(colour=status),size=1,alpha=.70)+scale_colour_manual(values=pal)+
       repel(lab)+labs(title="Fold change and FDR criteria"),"V02_threshold_classes",8,5.8)
  # V03 指定目标基因（未显著也可以标记），其它基因灰色背景。
  save(volcano+geom_point(colour="#CCD0D5",size=.9,alpha=.55)+
       geom_point(data=lab,aes(colour=direction),size=2.8)+
       scale_colour_manual(values=pal3)+repel(lab)+
       labs(title="Selected genes",subtitle="Selected labels do not imply significance"),"V03_target_focus",8,5.8)
  # V04 连续 FDR 色标与空心显著点，不把颜色当作 FC。
  hit <- v[v$status%in%c("Up","Down"),]
  save(volcano+geom_point(aes(colour=y),size=1.1,alpha=.75)+
       scale_colour_viridis_c(option="C",name="-log10 FDR")+
       geom_point(data=hit,shape=1,colour="#263746",size=1.4,stroke=.35)+
       repel(lab)+labs(title="Continuous evidence",subtitle="Outlined: both criteria met"),
       "V04_continuous_FDR",8,5.8)
  # V05 原始表达量编码面积。V06 MA 图；各方法表达尺度明确区分。
  ab <- v[is.finite(v$abundance_plot),]
  ablab <- lab[is.finite(lab$abundance_plot),]
  abtitle <- switch(engine,DESeq2="log10(baseMean + 1)",limma="AveExpr (native)",edgeR="logCPM (native)")
  if(nrow(ab)) {
    save(volcano %+% ab+geom_point(aes(colour=direction,size=abundance_plot),alpha=.65)+
         scale_colour_manual(values=pal3)+scale_size_continuous(name=abtitle,range=c(.65,3))+
         repel(ablab)+labs(title="Abundance-encoded volcano"),"V05_abundance_volcano",8,5.8)
    save(ggplot(ab,aes(abundance_plot,log2FC))+
         geom_hline(yintercept=c(-lfc_cut,0,lfc_cut),linetype=c(2,1,2),linewidth=.35,colour="#8A8F97")+
         geom_point(aes(colour=direction),size=.9,alpha=.65)+scale_colour_manual(values=pal3)+
         geom_text_repel(data=ablab,aes(label=symbol),seed=2026,size=3,max.overlaps=Inf,max.time=2)+
         labs(title="MA-style abundance plot",x=abtitle,y=expression(log[2]~fold~change)),
         "V06_MA",8,5.6)
  } else warning("Abundance unavailable: V05 and V06 skipped")
  # V07 有符号效应图，仅显示已选择的真实效应；没有 CI 列时不虚构误差棒。
  if(nrow(lab)) {
    lab$symbol <- factor(lab$symbol,levels=lab$symbol[order(lab$log2FC,lab$gene,method="radix")])
    save(ggplot(lab,aes(log2FC,symbol,colour=direction))+
         geom_vline(xintercept=0,colour="#777777",linewidth=.45)+
         geom_segment(aes(x=0,xend=log2FC,yend=symbol),linewidth=.65)+
         geom_point(size=2.9)+scale_colour_manual(values=pal3)+
         labs(title="Selected gene effect sizes",x=expression(log[2]~fold~change),y=NULL),
         "V07_signed_effect",7,max(4.4,.28*nrow(lab)+2))
  } else warning("No selected genes: V07 skipped; specify labels")
  invisible(d)
}
# 命令行：Rscript bulk_de_gallery.R results.csv figures DESeq2 "treated vs control"
# RStudio：source("bulk_de_gallery.R"); bulk_de_gallery(...,labels=c("gene_id"))
if(sys.nframe()==0L) {
  a <- commandArgs(trailingOnly=TRUE)
  if(length(a)!=4) stop("Usage: Rscript bulk_de_gallery.R input out DESeq2|limma|edgeR contrast")
  bulk_de_gallery(a[1],a[2],a[3],contrast=a[4])
}
