# Stage 3.8 | 已有拟时序六种绘图；不推断根、轨迹、分支或差异基因
library(ggplot2)
library(ggridges)
library(scales)

# ===== 1. 用户修改参数 =====
metadata <- "data/trajectory_cells.csv" # cell_id,celltype,pseudotime,x,y
expression <- "data/trajectory_expression.csv" # cell_id, 每个基因一列，已处理表达值
graph <- NULL # 可选 x,y,xend,yend：真实轨迹边或 PAGA 抽象边，与 metadata 同坐标系
graph_label <- "Existing inferred graph"
graph_weight_col <- NULL # 仅对已有数值权重边使用，例如 PAGA_connectivity
graph_min_weight <- NULL # 仅过滤展示，不重新推断；NULL 不过滤
embedding_label <- "UMAP"
expression_label <- "Log-normalized expression" # 须对应输入表达尺度
out <- "results/trajectory_gallery"
genes <- c("Gata1","Mpo","Elane","Cebpa") # 手动指定已有表达表基因
facet_groups <- NULL # 默认所有细胞类型；可缩小展示范围
group_order <- NULL # 默认按已有拟时序中位数排序
palette <- NULL
n_bins <- 30L # 等间隔拟时序分箱，不是等细胞数分箱
min_bin_cells <- 3L # 不足的箱展示 NA，不外插
point_size <- .6
trend_mode <- "median" # median: 分箱中位数；gam: 描述性平滑曲线（不做推断检验）
gam_k <- 5L
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# ===== 2. 输入检查 =====
m <- read.csv(metadata,stringsAsFactors=FALSE,check.names=FALSE)
req <- c("cell_id","celltype","pseudotime","x","y")
if(!all(req %in% names(m))) stop("metadata 缺列：",paste(setdiff(req,names(m)),collapse=", "))
m <- m[,req]
m$cell_id <- as.character(m$cell_id); m$celltype <- as.character(m$celltype)
if(anyNA(m$cell_id)||anyNA(m$celltype)||anyDuplicated(m$cell_id)||
 any(!nzchar(m$cell_id))||any(!nzchar(m$celltype))) stop("cell_id 必须唯一，细胞类型不可缺失")
if(!all(vapply(m[c("pseudotime","x","y")],is.numeric,logical(1)))||
 any(!is.finite(m$x)|!is.finite(m$y))) stop("坐标必须为有限数值、pseudotime 为数值")
m$ordered <- is.finite(m$pseudotime)
p <- m[m$ordered,]
if(nrow(p)<5||length(unique(p$pseudotime))<2) stop("无足够有限拟时序")
# 无限/NA 轨迹细胞保留在总图中，分布/基因图仅使用有限拟时序细胞
all_groups <- unique(m$celltype)
if(is.null(group_order)) {
 med <- tapply(p$pseudotime,p$celltype,median)
 group_order <- c(names(sort(med)),setdiff(all_groups,names(med)))
}
if(!setequal(group_order,all_groups)||anyDuplicated(group_order)) stop("group_order 不匹配")
m$celltype <- factor(m$celltype,levels=group_order)
p$celltype <- factor(p$celltype,levels=group_order)
if(is.null(facet_groups)) facet_groups <- group_order
if(!all(facet_groups %in% group_order)||anyDuplicated(facet_groups)||!length(facet_groups)) stop("facet_groups 不匹配")
if(is.null(palette)) palette <- setNames(hcl.colors(length(group_order),"Dark 3"),group_order)
if(!all(group_order %in% names(palette))) stop("palette 未覆盖所有细胞类型")
write.csv(m,file.path(out,"source_cells.csv"),row.names=FALSE)
write.csv(data.frame(celltype=group_order,total=as.integer(table(m$celltype)),finite=as.integer(table(p$celltype))),
 file.path(out,"source_group_counts.csv"),row.names=FALSE)
write.csv(data.frame(n_bins,min_bin_cells,embedding_label,expression_label,graph_label),
 file.path(out,"parameters_trajectory.csv"),row.names=FALSE)

# ===== 3. 公用视觉样式 =====
theme_space <- theme_void(base_size=11)+theme(plot.title=element_text(face="bold",size=13),
 plot.subtitle=element_text(colour="grey35"),legend.position="right")
theme_data <- theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),
 plot.title=element_text(face="bold",size=13),strip.background=element_rect(fill="#EDF1F4",colour=NA))
save_plot <- function(g,id,w,h) {
 ggsave(file.path(out,paste0(id,".pdf")),g,width=w,height=h,bg="white")
 ggsave(file.path(out,paste0(id,".png")),g,width=w,height=h,dpi=300,bg="white")
}
# T01：原坐标及原推断拟时序；只有用户提供真实边时才覆盖轨迹
m$plot_time <- m$pseudotime
m$plot_time[!m$ordered] <- NA_real_
g1 <- ggplot(m,aes(x,y))+geom_point(aes(colour=plot_time),size=point_size)+
 scale_colour_viridis_c(option="C",na.value="#D8D8D8",name="Pseudotime")
if(!is.null(graph)) {
 e <- read.csv(graph)
 cols <- c("x","y","xend","yend")
 if(!all(cols %in% names(e))||!all(vapply(e[cols],is.numeric,logical(1)))||
    any(!is.finite(as.matrix(e[cols])))) stop("graph 坐标格式错误")
 write.csv(e,file.path(out,"source_graph_edges.csv"),row.names=FALSE)
 shown <- e
 if(!is.null(graph_min_weight)) {
  if(is.null(graph_weight_col)||!graph_weight_col %in% names(e)||!is.numeric(e[[graph_weight_col]])||
    any(!is.finite(e[[graph_weight_col]]))||length(graph_min_weight)!=1||!is.finite(graph_min_weight)) stop("graph 权重参数非法")
  shown <- e[e[[graph_weight_col]]>=graph_min_weight,]
 }
 if(nrow(shown)) g1 <- g1+geom_segment(data=shown,aes(x=x,y=y,xend=xend,yend=yend),
  inherit.aes=FALSE,colour="#252525",linewidth=.4,alpha=.65)
 write.csv(shown,file.path(out,"source_graph_displayed.csv"),row.names=FALSE)
}
g1 <- g1+coord_equal()+theme_space+
 labs(title=paste(embedding_label,"pseudotime"),subtitle=if(is.null(graph)) "No graph edges supplied" else paste0(graph_label,if(is.null(graph_min_weight)) "" else paste0("; displayed weight ≥ ",graph_min_weight)),
 caption=paste(sum(!m$ordered),"unordered cells shown in grey"))
save_plot(g1,"T01_pseudotime_embedding",8,7)

# T02：细胞亚群分面，灰背景为全部原始细胞，同一坐标与范围
v <- m[m$celltype %in% facet_groups,]
v$panel <- factor(v$celltype,levels=facet_groups)
g2 <- ggplot()+geom_point(data=m,aes(x,y),colour="#E1E3E5",size=point_size*.8)+
 geom_point(data=v,aes(x,y,colour=celltype),size=point_size)+
 facet_wrap(~panel,ncol=3)+coord_equal()+scale_colour_manual(values=palette,guide="none")+
 theme_space+theme(strip.text=element_text(face="bold"))+labs(title="Subpopulations in the same embedding")
save_plot(g2,"T02_subtype_embedding",11,max(5,ceiling(length(facet_groups)/3)*3))

# T03：各亚群拟时序的分布、箱线和中位数（细胞层面描述，无显著性检验）
n_group <- table(p$celltype)
valid <- names(which(vapply(split(p$pseudotime,p$celltype),function(z) length(z)>=5&&length(unique(z))>=2,logical(1))))
med <- aggregate(pseudotime~celltype,p,median)
small <- p[!p$celltype %in% valid,]
g3 <- ggplot(p,aes(pseudotime,celltype,fill=celltype))+
 geom_violin(data=p[p$celltype %in% valid,],orientation="y",scale="width",trim=TRUE,alpha=.65,colour=NA)+
 geom_boxplot(data=p[p$celltype %in% valid,],orientation="y",width=.15,outlier.shape=NA,fill="white",linewidth=.3)+
 geom_point(data=small,colour="#555555",size=1.5)+geom_point(data=med,colour="#252525",size=1.3)+
 scale_fill_manual(values=palette,guide="none")+theme_data+
 labs(title="Pseudotime by cell population",subtitle="Finite pseudotime only; each distribution describes cells, not biological replicates",x="Pseudotime",y=NULL)
save_plot(g3,"T03_pseudotime_violin",9,max(5,length(group_order)*.33+2))
write.csv(med,file.path(out,"source_group_medians.csv"),row.names=FALSE)

# T04：山脊密度图，用同一个拟时序横轴；不比较不同行系各自任意尺度
groups <- split(p$pseudotime,p$celltype)
ridge_groups <- names(groups)[vapply(groups,function(z) length(z)>=5&&length(unique(z))>=2,logical(1))]
ridge <- p[p$celltype %in% ridge_groups,]
if(nrow(ridge)) {
 g4 <- ggplot(ridge,aes(pseudotime,celltype,fill=celltype))+
  geom_density_ridges(scale=1.05,alpha=.75,colour="white",linewidth=.25,rel_min_height=.01)+
  scale_fill_manual(values=palette,guide="none")+coord_cartesian(xlim=range(p$pseudotime))+theme_data+
  labs(title="Pseudotime density",subtitle="Small or constant groups omitted; see group counts",x="Pseudotime",y=NULL)
 save_plot(g4,"T04_pseudotime_ridge",9,max(5,length(ridge_groups)*.37+2))
 write.csv(ridge,file.path(out,"source_ridge_cells.csv"),row.names=FALSE)
} else message("T04 skipped: insufficient nonconstant groups")

# ===== 4. 关键基因：仅选用已有表达表 =====
a <- read.csv(expression,stringsAsFactors=FALSE,check.names=FALSE)
if(!"cell_id" %in% names(a)) stop("expression 缺少 cell_id")
a$cell_id <- as.character(a$cell_id)
if(anyNA(a$cell_id)||anyDuplicated(a$cell_id)) stop("expression cell_id 必须唯一")
if(!length(genes)||anyDuplicated(genes)||!all(genes %in% names(a))) stop("指定基因不存在或重复")
if(!all(vapply(a[genes],is.numeric,logical(1)))||any(!is.finite(as.matrix(a[genes])))) stop("表达必须为有限数值")
i <- match(p$cell_id,a$cell_id)
if(anyNA(i)) stop("表达表缺少有限拟时序细胞；禁止按位置合并")
if(n_bins<2||min_bin_cells<1) stop("分箱参数不合法")
breaks <- seq(min(p$pseudotime),max(p$pseudotime),length.out=n_bins+1L)
mid <- (head(breaks,-1)+tail(breaks,-1))/2
p$bin <- cut(p$pseudotime,breaks=breaks,include.lowest=TRUE,labels=FALSE)
long <- data.frame(cell_id=rep(p$cell_id,times=length(genes)),celltype=rep(p$celltype,times=length(genes)),
 pseudotime=rep(p$pseudotime,times=length(genes)),bin=rep(p$bin,times=length(genes)),
 gene=factor(rep(genes,each=nrow(p)),levels=genes),value=as.numeric(as.matrix(a[i,genes,drop=FALSE])))
# 每个等宽箱内总体表达平均数和中位数；缺箱不补零，不跨缺箱连线
b <- aggregate(value~gene+bin,long,function(z) c(mean=mean(z),median=median(z),n=length(z)))
b <- cbind(b[c("gene","bin")],as.data.frame(b$value))
grid <- expand.grid(gene=genes,bin=seq_len(n_bins),stringsAsFactors=FALSE)
b <- merge(grid,b,by=c("gene","bin"),all.x=TRUE,sort=FALSE)
b$n[is.na(b$n)] <- 0
b$mean[b$n<min_bin_cells] <- NA_real_; b$median[b$n<min_bin_cells] <- NA_real_
b$mid <- mid[b$bin]
b$gene <- factor(b$gene,levels=genes)
b <- b[order(b$gene,b$bin),]
write.csv(long,file.path(out,"source_gene_cell_values.csv"),row.names=FALSE)
write.csv(b,file.path(out,"source_gene_bins.csv"),row.names=FALSE)

# T05：单细胞散点 + 描述性中位数线/GAM；不做差异显著性检验
b$trend <- b$median
trend_label <- "Black line: median per equal-width bin"
if(trend_mode=="gam") {
 if(!requireNamespace("mgcv",quietly=TRUE)) stop("GAM 模式需要 mgcv")
 if(gam_k<3) stop("gam_k 至少为3")
 for(g in genes) {
  q <- long[long$gene==g,]
  idx <- which(b$gene==g & b$n>=min_bin_cells)
  if(length(unique(q$pseudotime))<gam_k||length(idx)<2) stop("GAM 拟合数据不足：",g)
  fit <- mgcv::gam(value~s(pseudotime,bs="cs",k=gam_k),data=q,method="REML")
  b$trend[idx] <- as.numeric(predict(fit,newdata=data.frame(pseudotime=b$mid[idx]),type="response"))
 }
 trend_label <- paste("Black line: descriptive GAM; k =",gam_k)
} else if(trend_mode!="median") stop("trend_mode 应为 median 或 gam")
write.csv(b[c("gene","bin","mid","n","trend")],file.path(out,"source_gene_trend.csv"),row.names=FALSE)
write.csv(data.frame(trend_mode,gam_k),file.path(out,"parameters_trend.csv"),row.names=FALSE)
g5 <- ggplot(long,aes(pseudotime,value,colour=celltype))+
 geom_point(size=.65,alpha=.42)+
 geom_line(data=b,aes(mid,trend,group=gene),inherit.aes=FALSE,colour="#242424",linewidth=.75)+
 facet_wrap(~gene,scales="free_y",ncol=2)+scale_colour_manual(values=palette)+
 theme_data+theme(legend.position="bottom")+guides(colour=guide_legend(ncol=5,override.aes=list(alpha=1,size=2)))+
 labs(title="Gene expression along pseudotime",subtitle=trend_label,x="Pseudotime",y=expression_label,colour="Population")
save_plot(g5,"T05_gene_trends",10,max(6,ceiling(length(genes)/2)*3+2))

# T06：每个基因分箱平均表达做行内 Z-score；恒定基因不伪造变化，缺失以灰表示
b$z <- NA_real_
for(g in genes) {
 idx <- which(b$gene==g & is.finite(b$mean))
 if(length(idx)>=2&&sd(b$mean[idx])>0) b$z[idx] <- as.numeric(scale(b$mean[idx]))
}
write.csv(b,file.path(out,"source_gene_heatmap.csv"),row.names=FALSE)
lim <- max(c(1,abs(b$z[is.finite(b$z)])))
g6 <- ggplot(b,aes(mid,gene,fill=z))+geom_tile(width=diff(breaks)[1],height=.92)+
 scale_fill_gradient2(low="#345E9C",mid="white",high="#B84E47",midpoint=0,limits=c(-lim,lim),
 na.value="#D3D3D3",name="Row Z-score")+theme_data+theme(panel.grid=element_blank())+
 labs(title="Binned expression dynamics",subtitle="Grey: insufficient cells or constant gene",x="Pseudotime",y=NULL)
save_plot(g6,"T06_dynamic_heatmap",10,max(4,length(genes)*.42+2))
writeLines(c("Existing pseudotime only; no root choice, graph fitting or inference. Cell-level descriptive plots.",
 capture.output(sessionInfo())),file.path(out,"sessionInfo_trajectory.txt"))
