# T07 | CytoTRACE2 已有预测结果：按表型展示分化潜能，不重新预测
library(ggplot2)
input <- "data/cytotrace2_predictions.csv"
input_mode <- "csv" # csv / seurat
out <- "results/trajectory_gallery"
cell_id_col <- "cell_id"
group_col <- NULL # 如 "celltype"；NULL 展示全体，不把预测类别伪装为独立表型
score_col <- "CytoTRACE2_Score" # 可换 CytoTRACE2_Relative，但不会加绝对潜能分界
group_order <- NULL
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(input_mode=="seurat") {
 if(!requireNamespace("SeuratObject",quietly=TRUE)) stop("请在能读取对象的原环境加载 SeuratObject")
 o <- readRDS(input)
 if(!inherits(o,"Seurat")) stop("不是 Seurat 对象")
 m <- o[[]]
 m[[cell_id_col]] <- rownames(m)
 rm(o)
} else if(input_mode=="csv") {
 m <- read.csv(input,stringsAsFactors=FALSE,check.names=FALSE)
} else stop("input_mode 必须为 csv 或 seurat")
if(!all(c(cell_id_col,score_col) %in% names(m))) stop("缺少 cell_id 或 CytoTRACE2 评分列")
if(!score_col %in% c("CytoTRACE2_Score","CytoTRACE2_Relative","preKNN_CytoTRACE2_Score")) stop("请明确选择官方评分列")
d <- data.frame(cell_id=as.character(m[[cell_id_col]]),score=m[[score_col]])
if(anyNA(d$cell_id)||anyDuplicated(d$cell_id)||any(!nzchar(d$cell_id))||
 !is.numeric(d$score)||any(!is.finite(d$score)|d$score<0|d$score>1)) stop("细胞 ID 或评分范围不合法")
if(is.null(group_col)) d$group <- "All cells" else {
 if(!group_col %in% names(m)) stop("找不到分组列")
 d$group <- as.character(m[[group_col]])
 if(anyNA(d$group)||any(!nzchar(d$group))) stop("分组不可缺失")
 if(group_col %in% c("CytoTRACE2_Potency","preKNN_CytoTRACE2_Potency")) stop("请使用独立细胞表型，不使用由评分确定的预测类别作为分组")
}
if(is.null(group_order)) group_order <- names(sort(tapply(d$score,d$group,median)))
if(!setequal(group_order,d$group)||anyDuplicated(group_order)) stop("group_order 不匹配")
d$group <- factor(d$group,levels=group_order)
if("CytoTRACE2_Potency" %in% names(m)) d$predicted_potency <- m$CytoTRACE2_Potency
med <- aggregate(score~group,d,median)
n <- table(d$group)
valid <- names(which(vapply(split(d$score,d$group),function(z) length(z)>=5&&length(unique(z))>=2,logical(1))))
p <- ggplot(d,aes(score,group,fill=group))+
 geom_violin(data=d[d$group %in% valid,],orientation="y",scale="width",trim=TRUE,alpha=.65,colour=NA)+
 geom_boxplot(data=d[d$group %in% valid,],orientation="y",width=.14,outlier.shape=NA,fill="white",linewidth=.35)+
 geom_point(data=d[!d$group %in% valid,],size=1.8,colour="#444444")+
 geom_point(data=med,colour="#222222",size=1.5)+
 scale_fill_manual(values=setNames(hcl.colors(length(group_order),"Dark 3"),group_order),guide="none")+
 theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),plot.title=element_text(face="bold",size=13))
# 只有最终绝对评分使用官方类别分界；Relative 是同次运行内相对排序
if(score_col=="CytoTRACE2_Score") {
 p <- p+geom_vline(xintercept=(1:5)/6,linetype="dashed",colour="#888888",linewidth=.35)+
 scale_x_continuous(limits=c(0,1),breaks=seq(0,1,.2),expand=expansion(mult=.025),
  sec.axis=dup_axis(breaks=(seq_len(6)-.5)/6,labels=c("Diff.","Uni.","Oligo.","Multi.","Pluri.","Toti."),
                   name="Official predicted potency ranges"))+
 labs(x="CytoTRACE2 absolute predicted potency score")
} else {
 p <- p+scale_x_continuous(limits=c(0,1),breaks=seq(0,1,.2))+
 labs(x=score_col,subtitle="Relative/pre-KNN scores not interpreted using the final-score potency bins")
}
p <- p+labs(title="Predicted developmental potential",y=NULL,
 caption="Predicted potency, not measured lineage fate; distributions are cell-level summaries.")
ggsave(file.path(out,"T07_CytoTRACE2_potency.pdf"),p,width=10,height=max(4,length(group_order)*.44+2),bg="white")
ggsave(file.path(out,"T07_CytoTRACE2_potency.png"),p,width=10,height=max(4,length(group_order)*.44+2),dpi=300,bg="white")
write.csv(d,file.path(out,"source_cytotrace2_scores.csv"),row.names=FALSE)
write.csv(data.frame(group=group_order,n=as.integer(n),median=med$score[match(group_order,med$group)]),
 file.path(out,"source_cytotrace2_groups.csv"),row.names=FALSE)
writeLines(c("Official score values unchanged; no comparison of Relative across runs; no tests of phenotype differences.",
 capture.output(sessionInfo())),file.path(out,"sessionInfo_CytoTRACE2.txt"))
