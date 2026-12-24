# Case002: 参考 Wang et al. J Transl Med 2026 Fig.5 的原创可视化
# 不重新计算 CellChat。可直接读取未合并的 CellChat RDS，或已导出的通讯表。
# RStudio 按章节执行；先改参数。未做差异显著性检验，不推断因果。
library(ggplot2)
library(patchwork)
library(circlize)
library(gridGraphics)
library(grid)
library(ComplexHeatmap)

# ===== 0. 参数及输入 =====
input_dir <- Sys.getenv("CASE002_INPUT", "data/case002")
output_dir <- Sys.getenv("CASE002_OUTPUT", "results/case002")
input_mode <- Sys.getenv("CASE002_MODE", "rds") # rds 或 csv
focal <- Sys.getenv("CASE002_FOCAL", "c05")
threshold <- 0.05
chosen_pathways <- NULL # 手动指定如 c("CCL","FN1","SPP1")；NULL = 显著通路全部
chosen_pairs <- NULL # 手动指定 interaction_name；NULL = 按焦点相关概率选择前6，仅用于展示
top_pairs_n <- 6
max_pairs_per_pathway <- 8
subtype_order <- NULL # 自己指定顺序
major_order <- NULL
chord_focal_only <- TRUE
fixture <- identical(Sys.getenv("CASE002_FIXTURE"),"true")
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
panel_dir <- file.path(output_dir,"Panels")
source_dir <- file.path(output_dir,"Source_Data")
dir.create(panel_dir,showWarnings=FALSE)
dir.create(source_dir,showWarnings=FALSE)
# 两个粒度分别推断的网络：不是将亚群概率相加冒充重新推断的谱系网络。
if (input_mode == "rds") {
  if (!requireNamespace("CellChat", quietly=TRUE)) stop("请在原 CellChat 环境运行，或导出 CSV")
  sub_object <- readRDS(file.path(input_dir,"subtypes_cellchat.rds"))
  major_object <- readRDS(file.path(input_dir,"lineages_cellchat.rds"))
  if (is.list(sub_object@idents) || is.list(major_object@idents)) stop("请使用未合并的单个 CellChat 对象")
  sub <- CellChat::subsetCommunication(sub_object, slot.name="net", thresh=threshold)
  major <- CellChat::subsetCommunication(major_object, slot.name="net", thresh=threshold)
  sub_groups <- levels(sub_object@idents)
  major_groups <- levels(major_object@idents)
  writeLines(as.character(packageVersion("CellChat")),file.path(output_dir,"CellChat_version.txt"))
} else if (input_mode == "csv") {
  sub <- read.csv(file.path(input_dir,"subtype_interactions.csv"),stringsAsFactors=FALSE)
  major <- read.csv(file.path(input_dir,"lineage_interactions.csv"),stringsAsFactors=FALSE)
  sub_groups <- read.csv(file.path(input_dir,"subtype_groups.csv"),stringsAsFactors=FALSE)$group
  major_groups <- read.csv(file.path(input_dir,"lineage_groups.csv"),stringsAsFactors=FALSE)$group
} else stop("input_mode 仅支持 rds 或 csv")
# 必需列沿用 subsetCommunication 命名。
required <- c("source","target","interaction_name","pathway_name","prob","pval")
for (d in list(sub,major)) {
  if (!all(required %in% names(d)) || anyNA(d[,required]) ||
      any(!is.finite(d$prob) | d$prob < 0) || any(!is.finite(d$pval) | d$pval < 0 | d$pval > 1) ||
      anyDuplicated(d[,c("source","target","interaction_name")])) stop("通讯表缺列、重复键或概率/P值异常")
}
if (is.null(subtype_order)) subtype_order <- sub_groups
if (is.null(major_order)) major_order <- major_groups
if (!setequal(subtype_order,sub_groups) || !setequal(major_order,major_groups) ||
    anyDuplicated(subtype_order) || anyDuplicated(major_order) ||
    !all(c(sub$source,sub$target) %in% subtype_order) ||
    !all(c(major$source,major$target) %in% major_order) || !focal %in% subtype_order) stop("分组名称或顺序不匹配")
sub <- sub[sub$pval < threshold & sub$prob > 0,,drop=FALSE]
major <- major[major$pval < threshold & major$prob > 0,,drop=FALSE]
if (!nrow(sub) || !nrow(major)) stop("没有符合阈值的通讯")
if (!focal %in% c(sub$source,sub$target)) stop("焦点亚群无显著通讯")
# 同一 interaction 不应映射到多个通路。
if (anyDuplicated(unique(sub[,c("interaction_name","pathway_name")])$interaction_name)) stop("配体受体 ID 对应多个通路")
pal <- setNames(hcl.colors(length(subtype_order),"Dark 3"),subtype_order)
major_pal <- setNames(hcl.colors(length(major_order),"Dark 3"),major_order)
theme_common <- theme_bw(base_size=10) + theme(panel.grid=element_blank(),
    plot.title=element_text(face="bold",size=11),legend.title=element_text(size=9))
write.csv(sub,file.path(source_dir,"filtered_subtype_interactions.csv"),row.names=FALSE)
write.csv(major,file.path(source_dir,"filtered_lineage_interactions.csv"),row.names=FALSE)

# ===== A. 全局信号角色：总发送、总接收强度 =====
# 概率求和；点面积为发送和接收显著 LR 边的总数，自分泌贡献两方向。
sub$source <- factor(sub$source,levels=subtype_order)
sub$target <- factor(sub$target,levels=subtype_order)
count <- xtabs(~source+target,data=sub)
weight <- xtabs(prob~source+target,data=sub)
roles <- data.frame(group=subtype_order,outgoing=as.numeric(rowSums(weight)),
                    incoming=as.numeric(colSums(weight)),n_edges=as.numeric(rowSums(count)+colSums(count)))
pA <- ggplot(roles,aes(outgoing,incoming,colour=group)) +
  geom_point(aes(size=n_edges),alpha=.85) + geom_text(aes(label=group),vjust=-.8,size=3,
                                                    check_overlap=TRUE,show.legend=FALSE) +
  scale_colour_manual(values=pal,guide="none") + scale_size_area(max_size=8,name="Edge count") +
  scale_x_continuous(expand=expansion(mult=.12)) + scale_y_continuous(expand=expansion(mult=.15)) +
  labs(title="Global intercellular signaling",x="Outgoing strength",y="Incoming strength") +
  theme_common
write.csv(roles,file.path(source_dir,"A_roles.csv"),row.names=FALSE)

# ===== B. 两张谱系网络 + 目标亚群双向网络 =====
major$source <- factor(major$source,levels=major_order)
major$target <- factor(major$target,levels=major_order)
major_count <- xtabs(~source+target,data=major)
major_weight <- xtabs(prob~source+target,data=major)
focal_weight <- weight
focal_weight[rownames(weight)!=focal,colnames(weight)!=focal] <- 0
# 小函数只服务于三个环形网络，避免重复布局代码。自分泌边用额外圆环，不画零长度箭头。
circle_network <- function(mat, colors, main) {
  n <- nrow(mat)
  a <- seq(0,2*pi,length.out=n+1)[seq_len(n)]
  nodes <- data.frame(group=rownames(mat),x=cos(a),y=sin(a),self=diag(mat))
  edge <- as.data.frame(as.table(mat)); names(edge) <- c("source","target","value")
  edge <- edge[edge$value>0 & edge$source!=edge$target,,drop=FALSE]
  edge$x <- nodes$x[match(edge$source,nodes$group)]
  edge$y <- nodes$y[match(edge$source,nodes$group)]
  edge$xend <- nodes$x[match(edge$target,nodes$group)]
  edge$yend <- nodes$y[match(edge$target,nodes$group)]
  # 缩短箭头终点，避免被细胞节点覆盖。
  edge$xend <- edge$xend*.94 + edge$x*.06
  edge$yend <- edge$yend*.94 + edge$y*.06
  ggplot() +
    geom_curve(data=edge,aes(x,y,xend=xend,yend=yend,colour=source,linewidth=value),
               curvature=.18,alpha=.55,arrow=arrow(length=unit(2,"mm"),type="closed")) +
    geom_point(data=nodes[nodes$self>0,,drop=FALSE],aes(x,y),shape=21,size=7,fill=NA,colour="grey40") +
    geom_point(data=nodes,aes(x,y,colour=group),size=4) +
    geom_text(data=nodes,aes(x*1.15,y*1.15,label=group),size=3,check_overlap=TRUE) +
    scale_colour_manual(values=colors,guide="none") + scale_linewidth_continuous(range=c(.25,2),name="Edge value") +
    coord_fixed(xlim=c(-1.45,1.45),ylim=c(-1.25,1.25),clip="off") +
    labs(title=main,caption="Outer node ring: self interaction present") + theme_void(base_size=9) +
    theme(plot.title=element_text(face="bold",hjust=.5))
}
b1 <- circle_network(major_count,major_pal,"Lineages: number of LR edges")
b2 <- circle_network(major_weight,major_pal,"Lineages: summed probability")
b3 <- circle_network(focal_weight,pal,paste(focal,"incoming and outgoing"))
pB <- wrap_plots(b1,b2,b3,nrow=1)
write.csv(major_count,file.path(source_dir,"B_lineage_count.csv"))
write.csv(major_weight,file.path(source_dir,"B_lineage_weight.csv"))
write.csv(focal_weight,file.path(source_dir,"B_focal_weight.csv"))

# ===== C. 双向信号通路热图 =====
if (is.null(chosen_pathways)) chosen_pathways <- sort(unique(sub$pathway_name))
if (!all(chosen_pathways %in% sub$pathway_name) || anyDuplicated(chosen_pathways)) stop("chosen_pathways 存在不可用值")
sc <- sub[sub$pathway_name %in% chosen_pathways,]
sc$pathway_name <- factor(sc$pathway_name,levels=chosen_pathways)
out <- xtabs(prob~pathway_name+source,data=sc)
inc <- xtabs(prob~pathway_name+target,data=sc)
# 两方向共用每条通路的最大强度归一化，保留绝对值供审查。不是不同通路之间的绝对比较。
den <- pmax(apply(out,1,max),apply(inc,1,max))
den[den==0] <- 1
out_d <- as.data.frame(as.table(out)); names(out_d) <- c("pathway","group","strength")
in_d <- as.data.frame(as.table(inc)); names(in_d) <- names(out_d)
out_d$direction <- "Outgoing"; in_d$direction <- "Incoming"
heat <- rbind(out_d,in_d)
heat$relative <- heat$strength/den[match(heat$pathway,rownames(out))]
heat$group <- factor(heat$group,levels=subtype_order)
heat$pathway <- factor(heat$pathway,levels=rev(chosen_pathways))
heat$direction <- factor(heat$direction,levels=c("Outgoing","Incoming"))
# V3: 复用通路图库 P04 的共享归一化和成熟注释热图布局。
heat_color <- circlize::colorRamp2(c(0,.5,1),c("white","#B4D9D0","#0B6457"))
hm <- function(m,ttl) ComplexHeatmap::Heatmap(sweep(as.matrix(m),1,den,"/"),
 name=ttl,col=heat_color,cluster_rows=FALSE,cluster_columns=FALSE,
 column_title=paste(ttl,"interaction strength"),column_title_gp=grid::gpar(fontsize=11,fontface="bold"),
 show_row_names=ttl=="Outgoing",row_names_side="left",rect_gp=grid::gpar(col="#DFE3E3",lwd=.4),
 top_annotation=ComplexHeatmap::HeatmapAnnotation(Cell=subtype_order,col=list(Cell=pal),show_legend=FALSE,show_annotation_name=FALSE),
 column_names_gp=grid::gpar(fontsize=8),row_names_gp=grid::gpar(fontsize=9))
pC <- wrap_elements(panel=grid::grid.grabExpr(ComplexHeatmap::draw(hm(out,"Outgoing")+hm(inc,"Incoming"),
 merge_legends=TRUE),width=13,height=6),clip=FALSE) +
 theme(plot.margin=margin(10,8,6,8))
write.csv(heat,file.path(source_dir,"C_pathway_strength.csv"),row.names=FALSE)

# ===== D. 焦点亚群发送/接收 LR 贡献度 =====
# 先在每个通路、方向内对所有伙伴求和，再除以该通路该方向全部显著 LR 概率总和。
# Top N 仅决定显示哪些条目，不重新归一化，保留完整分母和完整表。
ds <- sc[sc$source==focal,]; dr <- sc[sc$target==focal,]
if (!nrow(ds) || !nrow(dr)) stop("焦点亚群某一方向没有所选通路；请核查真实结果")
send <- aggregate(prob~pathway_name+interaction_name,ds,sum)
recv <- aggregate(prob~pathway_name+interaction_name,dr,sum)
send$direction <- "Sending";recv$direction <- "Receiving"
contribution <- rbind(send,recv)
contribution$denominator <- ave(contribution$prob,contribution$pathway_name,contribution$direction,FUN=sum)
contribution$relative <- contribution$prob/contribution$denominator
contribution <- contribution[order(contribution$direction,contribution$pathway_name,-contribution$relative),]
rank_key <- interaction(contribution$direction,contribution$pathway_name,drop=TRUE)
contribution$rank <- ave(seq_len(nrow(contribution)),rank_key,FUN=seq_along)
display <- contribution[contribution$rank<=max_pairs_per_pathway,]
# 共同 LR 标签保留，不因方向变换而伪造排序。
display$interaction_name <- factor(display$interaction_name,levels=unique(as.character(display$interaction_name)))
pD <- ggplot(display,aes(interaction_name,relative,fill=pathway_name)) +
  geom_col(width=.8) + facet_grid(direction~pathway_name,scales="free_x",space="free_x") +
  scale_fill_manual(values=setNames(hcl.colors(length(chosen_pathways),"Dark 3"),chosen_pathways),guide="none") +
  labs(title=paste(focal,"ligand-receptor contribution"),x="Ligand-receptor pairs",y="Fraction of focal pathway") +
  theme_common + theme(axis.text.x=element_text(angle=65,hjust=1,size=7),strip.text=element_text(size=8))
write.csv(contribution,file.path(source_dir,"D_all_contributions.csv"),row.names=FALSE)
write.csv(display,file.path(source_dir,"D_displayed_contributions.csv"),row.names=FALSE)

# ===== E. 指定配体受体弦图 =====
foc <- sub[sub$source==focal | sub$target==focal,]
# 自分泌在筛选 OR 时只保留一次。默认按真实概率自动选择展示，论文研究者可手动指定。
pair_rank <- aggregate(prob~interaction_name,foc,sum)
pair_rank <- pair_rank[order(-pair_rank$prob,pair_rank$interaction_name),]
if (is.null(chosen_pairs)) chosen_pairs <- head(pair_rank$interaction_name,top_pairs_n)
if (!length(chosen_pairs) || !all(chosen_pairs %in% foc$interaction_name) || anyDuplicated(chosen_pairs)) stop("选定 LR 不存在或重复")
chord_data <- if (chord_focal_only) foc else sub
chord_data <- chord_data[chord_data$interaction_name %in% chosen_pairs,]
chords <- vector("list",length(chosen_pairs))
for (i in seq_along(chosen_pairs)) {
  # 每张弦图单独闭包，以便 echoGrob 在最终 PDF 中重新绘制矢量图。
  plot_chord <- local({
    name <- chosen_pairs[i]
    edges <- chord_data[chord_data$interaction_name==name,c("source","target","prob")]
    edges$source <- as.character(edges$source); edges$target <- as.character(edges$target)
    used <- subtype_order[subtype_order %in% c(edges$source,edges$target)]
    function() {
      circos.clear()
      on.exit(circos.clear())
      par(mar=c(.7,.7,2,.7))
      circos.par(gap.degree=2,canvas.xlim=c(-1.3,1.3),canvas.ylim=c(-1.3,1.3))
      chordDiagram(edges,order=used,grid.col=pal[used],directional=1,
                   direction.type=c("diffHeight","arrows"),link.arr.type="big.arrow",
                   transparency=.4,annotationTrack="grid",preAllocateTracks=list(track.height=.13),reduce=0)
      circos.trackPlotRegion(track.index=1,bg.border=NA,panel.fun=function(x,y) {
        circos.text(CELL_META$xcenter,CELL_META$ylim[1],CELL_META$sector.index,
          facing="clockwise",niceFacing=TRUE,adj=c(0,.5),cex=.62)
      })
      title(main=name,cex.main=.9)
    }
  })
  chords[[i]] <- wrap_elements(full=echoGrob(plot_chord))
}
pE <- wrap_plots(chords,ncol=min(3,length(chords))) + plot_annotation(title=paste("Selected pair networks:",focal))
write.csv(chord_data,file.path(source_dir,"E_chord_edges.csv"),row.names=FALSE)

# ===== F. 同一焦点亚群的固定发送/固定接收气泡图 =====
# 使用同一个概率色阶。过滤后的缺失组合显示空白，不伪造零或未显著数值。
sending <- foc[foc$source==focal & foc$interaction_name %in% chosen_pairs,]
sending$partner <- as.character(sending$target);sending$direction <- rep(paste(focal,"-> partner"),nrow(sending))
receiving <- foc[foc$target==focal & foc$interaction_name %in% chosen_pairs,]
receiving$partner <- as.character(receiving$source);receiving$direction <- rep(paste("partner ->",focal),nrow(receiving))
dots <- rbind(sending,receiving)
dots$partner <- factor(dots$partner,levels=rev(subtype_order))
dots$interaction_name <- factor(dots$interaction_name,levels=chosen_pairs)
dots$direction <- factor(dots$direction,levels=c(paste(focal,"-> partner"),paste("partner ->",focal)))
pF <- ggplot(dots,aes(interaction_name,partner,colour=prob)) + geom_point(size=3) +
  facet_grid(~direction,drop=FALSE) + scale_x_discrete(drop=FALSE) + scale_y_discrete(drop=FALSE) +
  scale_colour_viridis_c(option="D",name="Communication probability",limits=range(c(0,dots$prob))) +
  labs(title="Focal bidirectional ligand-receptor communication",x="Ligand-receptor pairs",y="Partner cell group")+
  theme_common + theme(panel.grid.major=element_line(colour="grey92",linewidth=.3),
                         axis.text.x=element_text(angle=55,hjust=1))
write.csv(dots,file.path(source_dir,"F_directional_bubbles.csv"),row.names=FALSE)

# ===== 7. 保存所有 PDF 及组合图 =====
# B/E 是子组合；先转成单个矢量 grob，再作为整图面板，避免嵌套 layout 冲突。
panels <- list(A=pA,B=wrap_elements(full=patchworkGrob(pB)),C=pC,D=pD,
               E=wrap_elements(panel=patchworkGrob(pE),clip=FALSE)+theme(plot.margin=margin(10,8,6,8)),F=pF)
widths <- c(6,15,13,17,12,10); heights <- c(5,5,6,7,8,8)
for (i in seq_along(panels)) {
  message("Rendering ",names(panels)[i])
  panel <- panels[[i]]
  if (fixture) panel <- wrap_plots(list(panel),ncol=1) + plot_annotation(title="TEST FIXTURE - NOT BIOLOGICAL RESULTS")
  ggsave(file.path(panel_dir,paste0("Figure5",names(panels)[i],".pdf")),panel,
         width=widths[i],height=heights[i],useDingbats=FALSE)
}
design <- "
ABBB
CCCC
DDDD
EEFF
EEFF
"
title <- if (fixture) "TEST FIXTURE - NOT BIOLOGICAL RESULTS" else "Focal cellular communication atlas"
combined <- wrap_plots(panels,design=design,widths=rep(1,4),heights=c(1.15,1.2,1.4,1,1))+
  plot_annotation(title=title,tag_levels="A",theme=theme(plot.tag=element_text(face="bold",size=14)))
ggsave(file.path(output_dir,"Figure5_Combined.pdf"),combined,width=20,height=23,useDingbats=FALSE)
ggsave(file.path(output_dir,"Figure5_Combined.png"),combined,width=20,height=23,dpi=180)
write.csv(data.frame(focal,threshold,fixture,input_mode,chord_focal_only,max_pairs_per_pathway),
          file.path(output_dir,"parameters.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(output_dir,"sessionInfo.txt"))
