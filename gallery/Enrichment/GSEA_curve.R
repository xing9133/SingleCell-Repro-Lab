# E06 | GSEA 曲线：已有原始排名、基因集及 GSEA 结果，不重新计算 P 值
library(ggplot2)
input <- "data/gsea_plot_input.rds"
input_mode <- "fgsea" # fgsea / clusterProfiler
out <- "results/enrichment_gallery"
pathway_ids <- NULL # 推荐手动指定原结果中的 ID；默认选择调整后 P 值最小的3项
n_pathways <- 3L
dir.create(out,recursive=TRUE,showWarnings=FALSE)
z <- readRDS(input)

if(input_mode=="clusterProfiler") {
  # 保留原分析环境和 gseaResult 对象，使用 enrichplot 原生方法
  if(!requireNamespace("enrichplot",quietly=TRUE)) stop("请在原环境安装 enrichplot")
  if(!inherits(z,"gseaResult")) stop("输入必须是 gseaResult")
  tab <- as.data.frame(z)
  tab <- tab[is.finite(tab$p.adjust)&is.finite(tab$NES),]
  if(is.null(pathway_ids)) pathway_ids <- head(tab$ID[order(tab$p.adjust,tab$ID)],n_pathways)
  if(!length(pathway_ids)||!all(pathway_ids %in% tab$ID)||anyDuplicated(pathway_ids)) stop("pathway_ids 不合法")
  plot <- enrichplot::gseaplot2(z,geneSetID=pathway_ids,pvalue_table=TRUE,base_size=11)
  chosen <- tab[match(pathway_ids,tab$ID),]
  write.csv(chosen,file.path(out,"source_gsea_selected.csv"),row.names=FALSE)
  write.csv(data.frame(gene=names(z@geneList),statistic=as.numeric(z@geneList)),file.path(out,"source_gsea_ranks.csv"),row.names=FALSE)
  member <- lapply(pathway_ids,function(id) z@geneSets[[id]])
  write.csv(data.frame(pathway=rep(pathway_ids,lengths(member)),gene=unlist(member,use.names=FALSE)),
    file.path(out,"source_gsea_membership.csv"),row.names=FALSE)
  height <- 7
} else if(input_mode=="fgsea") {
  library(fgsea)
  library(patchwork)
  # list(stats = 原命名排名向量, pathways = 原命名基因集, results = 原 fgsea 结果,
  #      gseaParam = 原权重参数, scoreType = "std")
  if(!all(c("stats","pathways","results","gseaParam","scoreType") %in% names(z))) stop("缺少 GSEA 作图输入")
  if(!identical(z$scoreType,"std")) stop("此 fgsea 曲线模板仅支持原分析 scoreType=std")
  stats <- z$stats
  if(!is.numeric(stats)||is.null(names(stats))||anyNA(names(stats))||anyDuplicated(names(stats))||
     any(!nzchar(names(stats)))||any(!is.finite(stats))||any(diff(stats)>0)) stop("排名必须为原始降序、唯一命名、有限值向量")
  if(!is.numeric(z$gseaParam)||length(z$gseaParam)!=1||!is.finite(z$gseaParam)||z$gseaParam<0) stop("gseaParam 不合法")
  tab <- as.data.frame(z$results)
  req <- c("pathway","NES","padj","ES","size")
  if(!all(req %in% names(tab))||anyDuplicated(tab$pathway)) stop("fgsea results 格式不正确")
  tab <- tab[is.finite(tab$padj)&is.finite(tab$NES)&is.finite(tab$ES),]
  if(is.null(pathway_ids)) pathway_ids <- head(tab$pathway[order(tab$padj,tab$pathway)],n_pathways)
  if(!length(pathway_ids)||anyDuplicated(pathway_ids)||!all(pathway_ids %in% tab$pathway)||
     !all(pathway_ids %in% names(z$pathways))) stop("pathway_ids 不合法")
  chosen <- tab[match(pathway_ids,tab$pathway),]
  plots <- vector("list",length(pathway_ids))
  for(i in seq_along(pathway_ids)) {
    genes <- intersect(z$pathways[[pathway_ids[i]]],names(stats))
    if(length(genes)!=chosen$size[i]) stop("原基因集和排名与结果 size 不一致：",pathway_ids[i])
    # 仅按原排名重画运行富集分数，不调用 fgsea 重新置换或调整 P 值。
    plots[[i]] <- fgsea::plotEnrichment(z$pathways[[pathway_ids[i]]],stats,gseaParam=z$gseaParam)+
      labs(title=scales::label_wrap(75)(gsub("_"," ",pathway_ids[i],fixed=TRUE)),subtitle=sprintf("NES = %.2f; adjusted P = %s",chosen$NES[i],format(chosen$padj[i],digits=3,scientific=TRUE)))+
      theme_bw(base_size=11)+theme(plot.title=element_text(face="bold",size=11),panel.grid.minor=element_blank())
  }
  plot <- wrap_plots(plots,ncol=1)
  # list 列 leadingEdge 转为原始 ID 字符串；不改变数值
  for(n in names(chosen)) if(is.list(chosen[[n]])) chosen[[n]] <- vapply(chosen[[n]],paste,collapse="/",FUN.VALUE=character(1))
  write.csv(chosen,file.path(out,"source_gsea_selected.csv"),row.names=FALSE)
  write.csv(data.frame(gene=names(stats),statistic=as.numeric(stats)),file.path(out,"source_gsea_ranks.csv"),row.names=FALSE)
  member <- z$pathways[pathway_ids]
  write.csv(data.frame(pathway=rep(pathway_ids,lengths(member)),gene=unlist(member,use.names=FALSE)),
    file.path(out,"source_gsea_membership.csv"),row.names=FALSE)
  write.csv(data.frame(gseaParam=z$gseaParam,scoreType=z$scoreType),file.path(out,"parameters_fgsea.csv"),row.names=FALSE)
  height <- 3.5*length(pathway_ids)
} else stop("input_mode 应为 fgsea 或 clusterProfiler")
ggsave(file.path(out,"E06_GSEA_curves.pdf"),plot,width=10,height=height,bg="white")
ggsave(file.path(out,"E06_GSEA_curves.png"),plot,width=10,height=height,dpi=300,bg="white")
writeLines(c("No new GSEA inference; use original ranks, gene sets, settings and results.",
  capture.output(sessionInfo())),file.path(out,"sessionInfo_GSEA.txt"))
