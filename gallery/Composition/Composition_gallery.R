# Stage 3.6 | 细胞组成七种绘图方式；仅使用已完成注释的对象/表
# 参考 scCODA、speckle 的 sample-level composition 可视化；独立 ggplot2 实现
library(ggplot2)
library(scales)

# ===== 1. 修改输入参数 =====
input <- "data/composition_metadata.csv"
input_mode <- "metadata" # metadata / seurat / counts
out <- "results/composition_gallery"
sample_col <- "sample"
condition_col <- "condition"
celltype_col <- "celltype"
count_col <- "count" # counts 模式必须是长表，每行一个样本×细胞类型
condition_order <- NULL # 如 c("Control","Disease")
celltype_order <- NULL
reference <- NULL # 默认第一个 condition；建议手工指定
palette <- NULL # 可设命名向量，如 c(Microglia="#4477AA",Astrocyte="#CC6677")
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# ===== 2. 获取样本及细胞类型 =====
if(input_mode=="seurat") {
  # Seurat V4/V5 均读取 metadata，不访问 assay/layer
  if(!requireNamespace("SeuratObject",quietly=TRUE)) stop("请在原分析环境加载 SeuratObject")
  obj <- readRDS(input)
  if(!inherits(obj,"Seurat")) stop("输入不是 Seurat 对象")
  m <- obj[[]]
  rm(obj)
} else if(input_mode %in% c("metadata","counts")) {
  m <- read.csv(input,stringsAsFactors=FALSE,check.names=FALSE)
} else stop("input_mode 只能为 metadata、seurat 或 counts")
req <- c(sample_col,condition_col,celltype_col)
if(!all(req %in% names(m))) stop("缺少输入列：",paste(setdiff(req,names(m)),collapse=", "))
d <- data.frame(sample=as.character(m[[sample_col]]),condition=as.character(m[[condition_col]]),
                celltype=as.character(m[[celltype_col]]),stringsAsFactors=FALSE)
if(anyNA(d)||any(trimws(as.matrix(d))=="")) stop("sample、condition、celltype 不可缺失")
if(input_mode=="counts") {
  if(!count_col %in% names(m)) stop("counts 格式缺少 count 列")
  d$count <- m[[count_col]]
  if(!is.numeric(d$count)||any(!is.finite(d$count))||any(d$count<0|d$count!=floor(d$count))) stop("count 必须是非负整数")
  if(anyDuplicated(d[c("sample","celltype")])) stop("counts 模式样本×细胞类型必须唯一")
} else d$count <- 1L
samples <- unique(d[c("sample","condition")])
if(anyDuplicated(samples$sample)) stop("一个 sample 只能对应一个条件；配对供体应分别设置唯一 sample ID，供体 ID 另存")
if(is.null(condition_order)) condition_order <- unique(samples$condition)
if(is.null(celltype_order)) celltype_order <- sort(unique(d$celltype))
if(!setequal(condition_order,d$condition)||anyDuplicated(condition_order)) stop("condition_order 不匹配")
if(!setequal(celltype_order,d$celltype)||anyDuplicated(celltype_order)) stop("celltype_order 不匹配")
if(length(condition_order)<2) stop("本比较图库至少需要两个条件")
if(is.null(reference)) reference <- condition_order[1]
if(length(reference)!=1||!reference %in% condition_order) stop("reference 不匹配")
samples <- samples[order(match(samples$condition,condition_order),samples$sample),]
sample_order <- samples$sample
d$sample <- factor(d$sample,levels=sample_order)
d$celltype <- factor(d$celltype,levels=celltype_order)
# 完整样本×细胞类型表；未观察到的类型计数为零，不声称组织中绝对不存在
mat <- xtabs(count~sample+celltype,d)
if(any(rowSums(mat)==0)) stop("存在零总细胞样本，无法计算比例")
p <- as.data.frame(mat,stringsAsFactors=FALSE)
names(p)[3] <- "count"
p$condition <- factor(samples$condition[match(p$sample,samples$sample)],levels=condition_order)
p$sample <- factor(p$sample,levels=sample_order)
p$celltype <- factor(p$celltype,levels=celltype_order)
p$total <- as.numeric(rowSums(mat)[as.character(p$sample)])
p$proportion <- p$count/p$total
stopifnot(all(abs(tapply(p$proportion,p$sample,sum)-1)<1e-10))
# 每个样本等权；不是将组内细胞池化后算比例
means <- aggregate(proportion~condition+celltype,p,mean)
means$n_samples <- as.integer(table(samples$condition)[as.character(means$condition)])
ref <- means[means$condition==reference,]
delta <- means[means$condition!=reference,]
delta$delta_pp <- 100*(delta$proportion-ref$proportion[match(delta$celltype,ref$celltype)])
write.csv(p,file.path(out,"source_sample_proportions.csv"),row.names=FALSE)
write.csv(means,file.path(out,"source_condition_means.csv"),row.names=FALSE)
write.csv(delta,file.path(out,"source_reference_delta.csv"),row.names=FALSE)
write.csv(samples,file.path(out,"source_samples.csv"),row.names=FALSE)
write.csv(data.frame(reference=reference,input_mode=input_mode),file.path(out,"parameters.csv"),row.names=FALSE)

# ===== 3. 公用样式（配色只改变外观，不改变数据） =====
if(is.null(palette)) palette <- setNames(hcl.colors(length(celltype_order),"Dark 3"),celltype_order)
if(!all(celltype_order %in% names(palette))) stop("palette 未覆盖全部 celltype")
group_pal <- setNames(hcl.colors(length(condition_order),"Dark 2"),condition_order)
base <- theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),
  plot.title=element_text(face="bold",size=13),legend.title=element_blank(),
  strip.background=element_rect(fill="#F0F2F4",colour=NA),
  axis.text.x=element_text(angle=45,hjust=1))
save_plot <- function(plot,id,w,h) {
  ggsave(file.path(out,paste0(id,".pdf")),plot,width=w,height=h,device=grDevices::cairo_pdf)
  ggsave(file.path(out,paste0(id,".png")),plot,width=w,height=h,dpi=300)
}
percent_axis <- scale_y_continuous(labels=label_percent(accuracy=1),expand=expansion(mult=c(0,.04)))

# C01 单个样本 100% 堆叠，按条件分面
g1 <- ggplot(p,aes(sample,proportion,fill=celltype))+geom_col(width=.83)+
  facet_grid(~condition,scales="free_x",space="free_x")+
  scale_fill_manual(values=palette)+percent_axis+base+
  labs(title="Cell composition by sample",x=NULL,y="Captured cell fraction")
save_plot(g1,"C01_sample_stacked",max(9,length(sample_order)*.32+3),5.5)

# C02 每组样本等权平均组成（每组100%）
g2 <- ggplot(means,aes(condition,proportion,fill=celltype))+geom_col(width=.65)+
  scale_fill_manual(values=palette)+percent_axis+base+
  labs(title="Mean sample composition",x=NULL,y="Mean sample fraction")
save_plot(g2,"C02_condition_mean_stacked",8,5.5)

# C03 实际捕获细胞数；不是组织细胞绝对丰度
g3 <- ggplot(p,aes(sample,count,fill=celltype))+geom_col(width=.83)+
  facet_grid(~condition,scales="free_x",space="free_x")+
  scale_fill_manual(values=palette)+base+
  labs(title="Captured cell counts by sample",x=NULL,y="Captured cells")
save_plot(g3,"C03_sample_counts",max(9,length(sample_order)*.32+3),5.5)

# C04 样本分布；每点一个样本；不自动显著性检验
# 小样本组仅显示全部样本点及均值线，不夸大分位数的信息。
box_data <- p[p$condition %in% names(which(table(samples$condition)>=5)),]
g4 <- ggplot(p,aes(condition,proportion,colour=condition))+
  geom_boxplot(data=box_data,outlier.shape=NA,width=.55,alpha=.15)+
  geom_point(data=means,shape=95,size=7,show.legend=FALSE)+
  geom_point(position=position_jitter(width=.12,height=0,seed=42),size=2.4,alpha=.85)+
  facet_wrap(~celltype,scales="free_y",ncol=4)+
  scale_colour_manual(values=group_pal,guide="none")+
  scale_y_continuous(labels=label_percent(accuracy=.1),limits=c(0,NA))+
  base+labs(title="Sample-level proportions",x=NULL,y="Captured cell fraction",
  caption="Each point is one sample; horizontal line = mean; boxes shown only for groups with n ≥ 5.")
save_plot(g4,"C04_sample_distribution",11,max(5,ceiling(length(celltype_order)/4)*2.5))

# C05 样本 × 细胞类型绝对比例热图（不是 z-score）
g5 <- ggplot(p,aes(sample,celltype,fill=proportion))+geom_tile(colour="white",linewidth=.35)+
  facet_grid(~condition,scales="free_x",space="free_x")+
  scale_fill_gradient(low="#F7FAFA",high="#135E69",limits=c(0,max(p$proportion)),labels=label_percent(accuracy=1))+
  base+theme(panel.grid=element_blank(),legend.title=element_text(size=10))+
  labs(title="Cell fractions across samples",x=NULL,y=NULL,fill="Fraction")
save_plot(g5,"C05_sample_heatmap",max(9,length(sample_order)*.34+3),max(4,length(celltype_order)*.35+2))

# C06 条件均值点阵：点面积编码实际比例，点颜色对应细胞类型
g6 <- ggplot(means,aes(condition,celltype,size=proportion,colour=celltype))+
  geom_point(alpha=.9)+scale_colour_manual(values=palette,guide="none")+
  scale_size_area(max_size=12,labels=label_percent(accuracy=1),name="Mean fraction")+
  base+theme(legend.title=element_text(size=10))+labs(title="Mean sample fraction by condition",x=NULL,y=NULL)
save_plot(g6,"C06_mean_dot_matrix",8,max(4,length(celltype_order)*.45+2))

# C07 相对预设参考条件的百分比点差（不是 fold change 或显著性）
lim <- max(abs(delta$delta_pp)); if(lim==0) lim <- 1
g7 <- ggplot(delta,aes(delta_pp,celltype,fill=delta_pp>0))+
  geom_vline(xintercept=0,colour="grey50")+geom_col(width=.65)+
  facet_wrap(~condition,ncol=min(3,length(condition_order)-1))+
  scale_fill_manual(values=c("TRUE"="#B85C55","FALSE"="#427CA2"),guide="none")+
  scale_x_continuous(limits=c(-lim,lim),expand=expansion(mult=.12))+
  base+theme(axis.text.x=element_text(angle=0,size=9),panel.spacing.x=grid::unit(1.6,"lines"))+
  labs(title=paste("Mean fraction difference vs",reference),x="Percentage-point difference",y=NULL)
save_plot(g7,"C07_reference_delta",max(7,min(3,length(condition_order)-1)*4),
  max(4,ceiling((length(condition_order)-1)/3)*(length(celltype_order)*.35+1.8)))

writeLines(c("Descriptive composition of captured cells only; no differential abundance inference.",
  capture.output(sessionInfo())),file.path(out,"sessionInfo.txt"))
