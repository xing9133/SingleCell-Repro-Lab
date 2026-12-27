# Bulk RNA-seq：目标基因表达与队列验证图库
# 只读取分析结果；每张图独立输出。不会重新标准化、做差异分析或计算 P 值。
bulk_target_gallery <- function(expression_csv, out_dir, reference, case,
                                effects_csv = NULL, genes = NULL,
                                colors = c("#4575A4", "#D6604D"), ncol = 2) {
  library(ggplot2)
  if (length(reference) != 1 || length(case) != 1 || reference == case ||
      length(colors) != 2 || length(ncol) != 1 || ncol < 1) stop("检查组别、颜色与列数")
  d <- read.csv(expression_csv, check.names = FALSE, stringsAsFactors = FALSE,
                colClasses = "character")
  fields <- c("study", "gene", "sample", "group", "expression", "scale")
  if (!all(fields %in% names(d))) stop("缺少输入列：", paste(setdiff(fields, names(d)), collapse=", "))
  if (anyNA(d[fields]) || any(vapply(d[fields], function(x) any(!nzchar(trimws(x))), logical(1))))
    stop("必填字段不能缺失或为空")
  d$expression <- suppressWarnings(as.numeric(d$expression))
  if (any(!is.finite(d$expression))) stop("表达值必须为有限数值")
  if (!is.null(genes)) {
    if (!all(genes %in% d$gene)) stop("有目标基因未找到")
    d <- d[d$gene %in% genes, , drop=FALSE]
  }
  if (!nrow(d) || anyDuplicated(d[c("study","gene","sample")])) stop("空表或重复 study/gene/sample")
  if (!all(d$group %in% c(reference,case))) stop("输入只能包含指定的两个组")
  if (!"subject" %in% names(d)) d$subject <- ""
  d$subject[is.na(d$subject)] <- ""
  meta <- unique(d[c("study","sample","group","subject")])
  if (anyDuplicated(meta[c("study","sample")])) stop("同一队列样本的分组或配对标识不一致")
  d$group <- factor(d$group, levels=c(reference,case))
  d$panel <- paste(d$study, d$gene, d$scale, sep=" | ")
  if (anyDuplicated(unique(d[c("study","gene","panel")])[c("study","gene")]))
    stop("同一队列同一基因必须使用同一表达尺度")
  if (anyDuplicated(unique(d[c("study","gene","scale","panel")])$panel))
    stop("显示标签冲突")
  # 每个队列/基因分别汇总。没有完整两组的基因不应画对比。
  blocks <- split(d, d$panel)
  for (b in blocks) if (length(unique(b$group)) != 2) stop("缺失对照组或病例组：", b$panel[1])
  summary_table <- do.call(rbind, lapply(blocks, function(b) {
    do.call(rbind, lapply(split(b,b$group), function(x) {
      q <- quantile(x$expression,c(.25,.5,.75),names=FALSE)
      data.frame(study=x$study[1],gene=x$gene[1],scale=x$scale[1],panel=x$panel[1],
                 group=x$group[1],n=nrow(x),lower=q[1],median=q[2],upper=q[3],
                 distinct=length(unique(x$expression)))
    }))
  }))
  # 配对仅使用用户提供的 subject；同一 subject 每组必须恰好一个样本。
  paired <- d[FALSE,]
  delta <- data.frame()
  for (b in blocks) {
    if (all(b$subject == "")) next
    if (any(b$subject == "") || any(table(b$subject,b$group) != 1))
      stop("配对不完整或重复：", b$panel[1], "；不自动匹配或丢弃样本")
    paired <- rbind(paired,b)
    wide <- reshape(b[c("subject","group","expression")],idvar="subject",
                    timevar="group",direction="wide")
    delta <- rbind(delta,data.frame(study=b$study[1],gene=b$gene[1],scale=b$scale[1],
                    panel=b$panel[1],subject=wide$subject,
                    difference=wide[[paste0("expression.",case)]]-wide[[paste0("expression.",reference)]]))
  }
  # 标准化效果量和区间来自上游模型；此函数不从 VST/TPM 求 log2FC。
  e <- NULL
  if (!is.null(effects_csv)) {
    e <- read.csv(effects_csv, stringsAsFactors=FALSE, colClasses="character")
    ef <- c("study","gene","log2FC","lower","upper","method","contrast","interval")
    if (!all(ef %in% names(e)) || anyNA(e[ef]) ||
        any(vapply(e[ef],function(x) any(!nzchar(trimws(x))),logical(1)))) stop("效果表字段不完整")
    if (!is.null(genes)) e <- e[e$gene %in% genes,,drop=FALSE]
    if (!nrow(e) || anyDuplicated(e[c("study","gene")])) stop("效果表为空或重复")
    keys <- unique(d[c("study","gene")])
    if (nrow(merge(e,keys,by=c("study","gene"))) != nrow(e)) stop("效果表包含无表达记录的队列/基因")
    for (k in c("log2FC","lower","upper")) e[[k]] <- suppressWarnings(as.numeric(e[[k]]))
    if (any(!is.finite(as.matrix(e[c("log2FC","lower","upper")]))) ||
        any(e$lower > e$log2FC | e$upper < e$log2FC)) stop("效果量/区间无效")
    if (any(e$contrast != paste(case,"vs",reference))) stop("效果表对比方向不一致")
    if (length(unique(e$interval)) != 1) stop("区间定义不一致，不放在同一图")
    e$study_method <- paste(e$study,e$method,sep=" | ")
  }
  if (dir.exists(out_dir) && length(list.files(out_dir,all.files=TRUE,no..=TRUE)))
    stop("输出目录必须为空，避免旧图混入")
  dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
  write.csv(d,file.path(out_dir,"expression_source.csv"),row.names=FALSE)
  write.csv(summary_table,file.path(out_dir,"group_summary.csv"),row.names=FALSE)
  if (nrow(delta)) write.csv(delta,file.path(out_dir,"paired_difference.csv"),row.names=FALSE)
  if (!is.null(e)) write.csv(e,file.path(out_dir,"effect_source.csv"),row.names=FALSE)
  manifest <- data.frame(plot=character(),status=character(),reason=character())
  theme_pub <- theme_classic(base_size=11) +
    theme(strip.background=element_rect(fill="#F1F3F5",color=NA),
          strip.text=element_text(face="bold",size=9),legend.position="bottom",
          plot.title=element_text(face="bold"), plot.caption=element_text(hjust=0,size=8),
          panel.spacing=grid::unit(1,"lines"))
  color_scale <- scale_color_manual(values=setNames(colors,c(reference,case)))
  fill_scale <- scale_fill_manual(values=setNames(colors,c(reference,case)))
  facets <- facet_wrap(~panel,scales="free_y",ncol=ncol,
                       labeller=labeller(panel=label_wrap_gen(34)))
  height <- max(3.7,2.8*ceiling(length(blocks)/ncol)+0.7)
  width <- max(5,3.8*min(length(blocks),ncol))
  save_plot <- function(p,name,w=width,h=height) {
    ggsave(file.path(out_dir,paste0(name,".pdf")),p,width=w,height=h,device=grDevices::cairo_pdf,bg="white",limitsize=FALSE)
    ggsave(file.path(out_dir,paste0(name,".png")),p,width=w,height=h,dpi=300,limitsize=FALSE)
    manifest <<- rbind(manifest,data.frame(plot=name,status="written",reason=""))
  }
  skip_plot <- function(name,reason) {
    manifest <<- rbind(manifest,data.frame(plot=name,status="skipped",reason=reason))
  }
  base <- ggplot(d,aes(group,expression,color=group,fill=group))
  common <- list(facets,color_scale,fill_scale,theme_pub,
                 labs(x=NULL,y="Expression (panel-specific scale)",color=NULL,fill=NULL),
                 guides(color="none",fill="none"))
  # G01 箱线 + 每个真实样本（离群点不重复绘制）
  p <- base + geom_boxplot(width=.48,alpha=.17,outlier.shape=NA,linewidth=.55) +
    geom_point(position=position_jitter(width=.10,height=0,seed=42),size=2,alpha=.85) +
    common + labs(title="Target expression",caption="Each point is an input sample; axes are independent across panels.")
  save_plot(p,"G01_box_points")
  # G02 分布 + 样本；小样本/恒定值不画虚假密度（整张跳过，保留 G01）
  if (all(summary_table$n >= 3 & summary_table$distinct >= 2)) {
    p <- base + geom_violin(trim=TRUE,alpha=.24,width=.82,linewidth=.45) +
      geom_point(position=position_jitter(width=.08,height=0,seed=42),size=1.9) +
      stat_summary(fun=median,geom="point",shape=23,size=2.8,fill="white",color="black") +
      common + labs(title="Expression distribution",caption="Density is descriptive; diamond = median.")
    save_plot(p,"G02_violin_points")
  } else skip_plot("G02_violin_points","At least one group has n < 3 or constant expression")
  # G03 同一 subject 连线；G04 配对差值（case - reference）
  if (nrow(paired)) {
    p <- ggplot(paired,aes(group,expression)) +
      geom_line(aes(group=subject),color="#A0A6AD",linewidth=.6) +
      geom_point(aes(color=group),size=2.5) + facets + color_scale + theme_pub +
      guides(color="none") + labs(title="Paired expression",x=NULL,y="Expression (panel-specific scale)")
    save_plot(p,"G03_paired_lines")
    p <- ggplot(delta,aes("Paired difference",difference)) +
      geom_hline(yintercept=0,linetype=2,color="grey55") +
      geom_point(position=position_jitter(width=.12,height=0,seed=42),size=2.4,color=colors[2]) +
      stat_summary(fun=median,geom="point",shape=23,size=3,fill="white") +
      facets + theme_pub + labs(title="Within-subject change",x=NULL,y=paste(case,"-",reference),
                                caption="Each point = one matched subject; diamond = median.")
    save_plot(p,"G04_paired_delta")
  } else {
    skip_plot("G03_paired_lines","No explicit subject pairs")
    skip_plot("G04_paired_delta","No explicit subject pairs")
  }
  # G05 中位数/IQR，与区间推断明确区分
  p <- ggplot(summary_table,aes(group,median,ymin=lower,ymax=upper,color=group)) +
    geom_pointrange(linewidth=.85,size=.75) + facets + color_scale + theme_pub +
    guides(color="none") + labs(title="Median and interquartile range",x=NULL,
            y="Expression (panel-specific scale)",caption="Intervals show IQR, not confidence intervals.")
  save_plot(p,"G05_median_IQR")
  # G06 队列内每个基因单独 Z-score，恒定基因保留 NA（灰色）
  z <- do.call(rbind,lapply(blocks,function(b) {
    b$z <- if (sd(b$expression)>0) (b$expression-mean(b$expression))/sd(b$expression) else NA_real_
    b
  }))
  z$sample_label <- paste(z$group,z$sample,sep=" | ")
  z$sample_label <- factor(z$sample_label,levels=unique(z$sample_label[order(z$group,z$sample)]))
  write.csv(z,file.path(out_dir,"heatmap_source.csv"),row.names=FALSE)
  p <- ggplot(z,aes(sample_label,gene,fill=z)) + geom_tile(color="white",linewidth=.25) +
    facet_wrap(~study,scales="free_x",ncol=1) +
    scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",midpoint=0,na.value="grey85") +
    theme_pub + theme(axis.line=element_blank(),axis.ticks=element_blank(),
                      axis.text.x=element_text(angle=55,hjust=1,size=8)) +
    labs(title="Target gene expression heatmap",x=NULL,y=NULL,fill="Row Z",
         caption="Z scores computed separately per study and gene; grey = constant expression.")
  save_plot(p,"G06_target_heatmap",max(6,.57*max(table(meta$study))+2),
            max(3.5,length(unique(z$study))*(2+.36*length(unique(z$gene)))))
  # G07 外部效应及真实区间，绝不汇总为 pooled effect
  if (!is.null(e)) {
    p <- ggplot(e,aes(log2FC,study_method)) +
      geom_vline(xintercept=0,linetype=2,color="grey60") +
      geom_segment(aes(x=lower,xend=upper,yend=study_method),linewidth=.8,color="#626A73") +
      geom_point(size=2.8,color="#275D82") + facet_wrap(~gene,ncol=ncol) + theme_pub +
      labs(title="Study-specific effect estimates",x=paste("log2 fold change:",case,"vs",reference),
           y=NULL,caption=paste(unique(e$interval),"| No pooled effect; intervals supplied by upstream models."))
    save_plot(p,"G07_effect_forest",max(7,width),max(3.5,ceiling(length(unique(e$gene))/ncol)*
                                                      (1.4+.42*length(unique(e$study_method)))+1))
  } else skip_plot("G07_effect_forest","No externally supplied model intervals")
  write.csv(manifest,file.path(out_dir,"plot_manifest.csv"),row.names=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(out_dir,"sessionInfo.txt"))
  invisible(manifest)
}
