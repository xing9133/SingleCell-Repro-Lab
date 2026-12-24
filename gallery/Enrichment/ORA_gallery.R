# Stage 3.7 | 6种 ORA 富集结果图（只读已完成的富集结果）
# 参考 enrichplot 的 dotplot/barplot/emapplot/cnetplot；独立 ggplot2 实现
library(ggplot2)
library(scales)
library(ggrepel)

# ===== 1. 参数 =====
input <- "data/ora_results.csv"
out <- "results/enrichment_gallery"
primary_contrast <- NULL # 指定展示的对比名；默认第一项
primary_direction <- "Up" # Up、Down、All 必须与表一致
top_n <- 12L
network_n <- 8L
gene_network_n <- 5L
max_genes <- 24L # 仅限制 E05 展示；完整边仍导出
min_jaccard <- .25
q_floor <- 1e-16 # 仅防止作图 -log10(0)，不修改原始 P 值
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# ===== 2. 已有结果 CSV =====
# contrast,direction,ID,Description,Count,GeneRatio,p.adjust,geneID
# geneID 为 ORA 命中基因，以 "/" 分隔；同一个表使用同一种 ID 体系
d <- read.csv(input,check.names=FALSE,stringsAsFactors=FALSE)
req <- c("contrast","direction","ID","Description","Count","GeneRatio","p.adjust","geneID")
if(!all(req %in% names(d))) stop("缺少列：",paste(setdiff(req,names(d)),collapse=", "))
d <- d[,req]
# 保持数字型 Entrez/term ID 也按字符键处理
for(k in c("contrast","direction","ID","Description","GeneRatio","geneID")) d[[k]] <- as.character(d[[k]])
if(anyNA(d)||anyDuplicated(d[c("contrast","direction","ID")])) stop("存在缺失或重复的 contrast/direction/ID")
if(!all(d$direction %in% c("Up","Down","All"))) stop("direction 必须为 Up、Down 或 All（非通路活性）")
if(!is.numeric(d$Count)||any(!is.finite(d$Count)|d$Count<=0|d$Count!=floor(d$Count))) stop("Count 必须为正整数")
if(!is.numeric(d$p.adjust)||any(!is.finite(d$p.adjust)|d$p.adjust<0|d$p.adjust>1)) stop("p.adjust 必须为 [0,1]")
if(!is.finite(q_floor)||q_floor<=0||q_floor>=1) stop("q_floor 不合法")
if(!all(grepl("^[0-9]+/[0-9]+$",d$GeneRatio))) stop("GeneRatio 需为 numerator/denominator，如 8/120")
num <- as.numeric(sub("/.*$","",d$GeneRatio))
den <- as.numeric(sub("^.*/","",d$GeneRatio))
if(any(num!=d$Count|den<num|den<=0)) stop("GeneRatio 与 Count 不一致")
hits <- strsplit(as.character(d$geneID),"/",fixed=TRUE)
if(any(vapply(hits,function(x) any(!nzchar(x))||anyDuplicated(x)>0,logical(1)))||
    any(lengths(hits)!=d$Count)) stop("geneID 命中数必须与 Count 一致、无重复")
if(anyDuplicated(unique(d[c("ID","Description")])$ID)) stop("相同 ID 的 Description 不一致")
d$ratio <- num/den
d$logq <- -log10(pmax(d$p.adjust,q_floor))
d$capped <- d$p.adjust<q_floor
d$profile <- paste(d$contrast,d$direction,sep=" | ")
labels <- unique(d[c("ID","Description")])
dup <- labels$Description[duplicated(labels$Description)]
d$label <- ifelse(d$Description %in% dup,paste0(d$Description," [",d$ID,"]"),d$Description)
if(is.null(primary_contrast)) primary_contrast <- d$contrast[1]
p <- d[d$contrast==primary_contrast & d$direction==primary_direction,]
if(!nrow(p)) stop("未找到 primary_contrast/primary_direction")
rank_terms <- function(x,n) head(x[order(x$p.adjust,-x$Count,x$ID),],n)
sel <- rank_terms(p,top_n)
sel$label <- factor(sel$label,levels=rev(sel$label))
write.csv(d,file.path(out,"source_all_terms.csv"),row.names=FALSE)
write.csv(sel,file.path(out,"source_primary_terms.csv"),row.names=FALSE)
write.csv(data.frame(primary_contrast,primary_direction,top_n,network_n,gene_network_n,max_genes,min_jaccard,q_floor),file.path(out,"parameters_ora.csv"),row.names=FALSE)

# ===== 3. 样式 =====
base <- theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),
  plot.title=element_text(face="bold",size=13),strip.background=element_rect(fill="#F1F3F5",colour=NA),
  axis.text.y=element_text(colour="#333333"))
grad <- c("#E1EFF1","#287C8E","#8A345C")
wrap <- function(x) label_wrap(42)(gsub("_"," ",x,fixed=TRUE))
save_plot <- function(plot,id,w,h) {
  ggsave(file.path(out,paste0(id,".pdf")),plot,width=w,height=h,bg="white")
  ggsave(file.path(out,paste0(id,".png")),plot,width=w,height=h,dpi=300,bg="white")
}
height <- max(5,nrow(sel)*.42+2)
# E01: 点面积是命中数，横轴是真实 GeneRatio，颜色是调整后 P 值的 -log10
g1 <- ggplot(sel,aes(ratio,label,size=Count,colour=logq))+geom_point()+
 scale_x_continuous(labels=label_percent(accuracy=1))+scale_y_discrete(labels=wrap)+
 scale_size_area(max_size=9)+scale_colour_gradientn(colours=grad,name="-log10(adj. P)")+
 base+labs(title="Enriched terms",subtitle=paste(primary_contrast,primary_direction),x="Gene ratio",y=NULL,size="Hit genes")
save_plot(g1,"E01_ORA_dot",10,height)

# E02: 所有 profile 每组选择同样数量的 top terms；同一颜色含义
parts <- split(d,d$profile)
chosen <- do.call(rbind,lapply(parts,rank_terms,n=top_n))
chosen$plot_label <- paste(chosen$label,chosen$profile,sep="|||")
chosen$plot_label <- factor(chosen$plot_label,levels=rev(unique(chosen$plot_label)))
g2 <- ggplot(chosen,aes(logq,plot_label,fill=direction))+geom_col(width=.7)+
 facet_wrap(~profile,scales="free_y",ncol=2)+
 scale_y_discrete(labels=function(x) wrap(vapply(strsplit(x,"|||",fixed=TRUE),function(z) z[1],character(1))))+
 scale_fill_manual(values=c(Up="#B85C55",Down="#427CA2",All="#258578"),guide="none")+
 base+labs(title="Enrichment by profile",x="-log10(adjusted P)",y=NULL)
# 避免把大量条件强行塞入单页，可在运行前筛选所需对比
save_plot(g2,"E02_grouped_bars",15,max(5,ceiling(length(parts)/2)*(top_n*.46+2)))
write.csv(chosen,file.path(out,"source_grouped_terms.csv"),row.names=FALSE)

# E03: 各组 top term 的并集，使用原始全表取值；未报告的组合为 NA（灰色）
ids <- unique(chosen$ID)
meta <- unique(d[c("ID","label")])
mat <- expand.grid(ID=ids,profile=unique(d$profile),stringsAsFactors=FALSE)
mat <- merge(mat,d[c("ID","profile","logq","p.adjust","Count")],by=c("ID","profile"),all.x=TRUE,sort=FALSE)
mat$label <- factor(meta$label[match(mat$ID,meta$ID)],levels=rev(meta$label[match(ids,meta$ID)]))
mat$profile <- factor(mat$profile,levels=unique(d$profile))
g3 <- ggplot(mat,aes(profile,label,fill=logq))+geom_tile(colour="white",linewidth=.35)+
 scale_fill_gradientn(colours=grad,na.value="#DDDDDD",name="-log10(adj. P)")+
 scale_y_discrete(labels=wrap)+base+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=40,hjust=1))+
 labs(title="Compared enrichment profiles",caption="Grey = not reported in the input table, not zero.",x=NULL,y=NULL)
save_plot(g3,"E03_profile_heatmap",max(9,length(parts)*1.2+5),max(5,length(ids)*.41+2))
write.csv(mat,file.path(out,"source_heatmap.csv"),row.names=FALSE)

# E04: 观测的命中基因 Jaccard 相似性网络（并非 GO 语义相似性）
t <- rank_terms(p,network_n)
nodes <- data.frame(ID=t$ID,label=t$label,Count=t$Count,logq=t$logq,
 x=cos(seq(0,2*pi,length.out=nrow(t)+1)[seq_len(nrow(t))]),
 y=sin(seq(0,2*pi,length.out=nrow(t)+1)[seq_len(nrow(t))]))
sets <- setNames(strsplit(t$geneID,"/",fixed=TRUE),t$ID)
edges <- data.frame(from=character(),to=character(),jaccard=numeric())
if(nrow(t)>1) {
 pairs <- combn(t$ID,2)
 for(i in seq_len(ncol(pairs))) {
   a <- sets[[pairs[1,i]]]; b <- sets[[pairs[2,i]]]
   edges <- rbind(edges,data.frame(from=pairs[1,i],to=pairs[2,i],
    jaccard=length(intersect(a,b))/length(union(a,b))))
 }
}
edges$x <- nodes$x[match(edges$from,nodes$ID)]
edges$y <- nodes$y[match(edges$from,nodes$ID)]
edges$xend <- nodes$x[match(edges$to,nodes$ID)]
edges$yend <- nodes$y[match(edges$to,nodes$ID)]
visible <- edges[edges$jaccard>=min_jaccard & edges$jaccard>0,]
g4 <- ggplot(nodes,aes(x,y))+
 geom_segment(data=visible,aes(x=x,y=y,xend=xend,yend=yend,linewidth=jaccard),inherit.aes=FALSE,colour="#8999A0",alpha=.45)+
 geom_point(aes(size=Count,colour=logq))+geom_text_repel(aes(label=wrap(label)),seed=42,size=3,max.overlaps=Inf,box.padding=.65,point.padding=.6)+
 scale_size_area(max_size=12)+scale_colour_gradientn(colours=grad,name="-log10(adj. P)")+
 scale_linewidth_continuous(range=c(.25,2.2),name="Hit Jaccard")+
 coord_equal(xlim=c(-1.55,1.55),ylim=c(-1.45,1.45))+theme_void(base_size=11)+
 labs(title="Enriched term overlap",subtitle=paste("Observed-hit Jaccard ≥",min_jaccard),size="Hit genes")
save_plot(g4,"E04_hit_overlap_network",11,9)
write.csv(nodes,file.path(out,"source_overlap_nodes.csv"),row.names=FALSE)
write.csv(edges,file.path(out,"source_overlap_edges.csv"),row.names=FALSE)

# E05: 双列基因-通路关联图。仅显示指定数量的命中基因；按共享通路数排序，非效应大小
t <- rank_terms(p,gene_network_n)
edges <- data.frame(ID=rep(t$ID,lengths(strsplit(t$geneID,"/",fixed=TRUE))),
 gene=unlist(strsplit(t$geneID,"/",fixed=TRUE),use.names=FALSE))
degree <- table(edges$gene)
keep <- head(names(degree)[order(-as.numeric(degree),names(degree))],max_genes)
shown <- edges[edges$gene %in% keep,]
left <- data.frame(ID=t$ID,label=t$label,y=seq(1,0,length.out=nrow(t)))
right <- data.frame(gene=keep,y=seq(1,0,length.out=length(keep)))
shown$y <- left$y[match(shown$ID,left$ID)]
shown$yend <- right$y[match(shown$gene,right$gene)]
g5 <- ggplot()+geom_segment(data=shown,aes(x=0,xend=1,y=y,yend=yend,colour=ID),alpha=.32,linewidth=.35)+
 geom_point(data=left,aes(x=0,y=y,colour=ID),size=4)+
 geom_point(data=right,aes(x=1,y=y),size=2,colour="#566573")+
 geom_text(data=left,aes(x=-.035,y=y,label=wrap(label)),hjust=1,size=3)+
 geom_text(data=right,aes(x=1.035,y=y,label=gene),hjust=0,size=3)+
 scale_colour_manual(values=setNames(hcl.colors(nrow(left),"Dark 3"),left$ID),guide="none")+
 coord_cartesian(xlim=c(-.7,1.35),ylim=c(-.06,1.06),clip="off")+theme_void(base_size=11)+
 labs(title="Term–hit gene membership",subtitle=paste(length(keep),"of",length(degree),"hit genes displayed; full membership exported"))
save_plot(g5,"E05_gene_term_network",13,max(6,length(keep)*.24+2))
write.csv(edges,file.path(out,"source_membership_all.csv"),row.names=FALSE)
write.csv(shown,file.path(out,"source_membership_displayed.csv"),row.names=FALSE)

# E07: 分别从 Up、Down 基因列表得到的 ORA；左/右是输入方向，不是通路活性
ud <- d[d$contrast==primary_contrast & d$direction %in% c("Up","Down"),]
if(all(c("Up","Down") %in% ud$direction)) {
 ud <- do.call(rbind,lapply(split(ud,ud$direction),rank_terms,n=top_n))
 ud$signed_logq <- ifelse(ud$direction=="Up",ud$logq,-ud$logq)
 ud$label <- factor(ud$label,levels=rev(unique(ud$label[order(ud$direction,ud$p.adjust,ud$ID)])))
 lim <- max(1,max(abs(ud$signed_logq)))
 g7 <- ggplot(ud,aes(signed_logq,label,fill=direction))+geom_col(width=.7,position="identity")+
  geom_vline(xintercept=0,colour="grey40")+scale_fill_manual(values=c(Up="#B85C55",Down="#427CA2"))+
  scale_y_discrete(labels=wrap)+scale_x_continuous(limits=c(-lim,lim),expand=expansion(mult=.04))+base+
  labs(title="ORA of up/down gene lists",subtitle="Direction denotes input gene list, not pathway activation",x="Signed -log10(adjusted P)",y=NULL,fill="Gene list")
 save_plot(g7,"E07_up_down_ORA",11,max(5,length(unique(ud$ID))*.43+2))
 write.csv(ud,file.path(out,"source_up_down.csv"),row.names=FALSE)
} else message("E07 skipped: need both Up and Down ORA results for the same contrast.")
writeLines(c("Original p.adjust unchanged; plot floor used only for transformation.",
 "ORA hit overlap is descriptive; direction denotes tested gene list.",capture.output(sessionInfo())),file.path(out,"sessionInfo_ORA.txt"))
