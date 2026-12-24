# CellChat V2 单条件对象，或已导出的显著互作 CSV；不重新推断
# 参考 https://github.com/jinworks/CellChat
library(ggplot2)
input <- "results/cellchat_final.rds"
out <- "results/cellchat_lr_gallery"
focal <- "Microglia"
pathways <- c("CCL","CXCL","SPP1")
threshold <- 0.05
top_n <- 20L
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(grepl("[.]csv$",input,ignore.case=TRUE)) {
 d <- read.csv(input,stringsAsFactors=FALSE)
} else {
 o <- readRDS(input)
 stopifnot(inherits(o,"CellChat"),is.factor(o@idents))
 d <- CellChat::subsetCommunication(o,slot.name="net",thresh=threshold)
}
required <- c("source","target","interaction_name","pathway_name","prob","pval")
stopifnot(all(required %in% names(d)),is.numeric(d$prob),is.numeric(d$pval),
 all(is.finite(d$prob)),all(is.finite(d$pval)),all(d$prob>=0),all(d$pval>=0&d$pval<=1),
 !anyNA(d[required]),!anyDuplicated(d[c("source","target","interaction_name")]))
d <- d[d$pval<threshold & d$prob>0,required,drop=FALSE]
stopifnot(nrow(d)>0,focal %in% c(d$source,d$target))
d$pair <- paste(d$source,d$target,sep=" → ")
mx <- max(d$prob)
rank_lr <- function(x) {
 a <- aggregate(prob~interaction_name,x,sum)
 head(a$interaction_name[order(-a$prob,a$interaction_name)],top_n)
}
select <- function(x,lr=rank_lr(x)) x[x$interaction_name %in% lr,,drop=FALSE]
save <- function(p,id,w=11,h=7) {
 ggsave(file.path(out,paste0(id,".pdf")),p,width=w,height=h)
 ggsave(file.path(out,paste0(id,".png")),p,width=w,height=h,dpi=300)
}
bubble <- function(x,xvar,title) {
 ggplot(x,aes(x=.data[[xvar]],y=interaction_name,color=prob,size=prob))+
 geom_point()+scale_color_viridis_c(limits=c(0,mx))+
 scale_size_area(max_size=6,limits=c(0,mx),guide="none")+
 theme_bw(base_size=10)+theme(panel.grid.minor=element_blank(),
 axis.text.x=element_text(angle=60,hjust=1))+
 labs(x=NULL,y=NULL,title=title,color="Inference probability")
}
send <- d[d$source==focal,,drop=FALSE]
recv <- d[d$target==focal,,drop=FALSE]
f <- d[d$source==focal | d$target==focal,,drop=FALSE]
lr <- rank_lr(f)
# L01 全局 top LR
save(bubble(select(d),"pair","Global top interactions"),"L01_global",14,8)
# L02/L03 焦点发送接收使用同一 LR 集合和色阶
if(nrow(send)) save(bubble(select(send,lr),"target",paste(focal,"outgoing")),"L02_sender")
if(nrow(recv)) save(bubble(select(recv,lr),"source",paste(focal,"incoming")),"L03_receiver")
# L04 双向分面，自环在两个方向中均展示
q_send <- select(send,lr)
q_send$direction <- rep("Outgoing",nrow(q_send))
q_send$partner <- q_send$target
q_recv <- select(recv,lr)
q_recv$direction <- rep("Incoming",nrow(q_recv))
q_recv$partner <- q_recv$source
q <- rbind(q_send,q_recv)
save(bubble(q,"partner",focal)+facet_wrap(~direction),"L04_bidirectional",13,7)
# L05 通路分块；同一概率尺度
q <- f[f$pathway_name %in% pathways,,drop=FALSE]
if(nrow(q)) save(bubble(select(q),"pair","Selected pathways")+
 facet_grid(pathway_name~.,scales="free_y",space="free_y"),"L05_pathways",12,10)
# L06 固定配体受体的发送接收矩阵
q <- d[d$interaction_name==lr[1],,drop=FALSE]
save(ggplot(q,aes(source,target,color=prob,size=prob))+geom_point()+
 scale_color_viridis_c(limits=c(0,mx))+scale_size_area(max_size=8,limits=c(0,mx),guide="none")+
 theme_bw()+theme(axis.text.x=element_text(angle=45,hjust=1))+
 labs(title=lr[1],color="Inference probability"),"L06_lr_matrix",8,7)
# L07 概率与 p 值分开编码；零 p 值单列，不伪造精确 p
q <- select(f,lr)
q$p_category <- factor(ifelse(q$pval==0,"0 (reported)",ifelse(q$pval<=0.01,"0 < p ≤ 0.01","0.01 < p < threshold")))
save(ggplot(q,aes(pair,interaction_name,color=prob,shape=p_category))+
 geom_point(size=3)+scale_color_viridis_c(limits=c(0,mx))+theme_bw()+
 theme(axis.text.x=element_text(angle=60,hjust=1))+
 labs(x=NULL,y=NULL,color="Inference probability",shape="Reported p category"),"L07_probability_p",12,8)
write.csv(d,file.path(out,"source_significant_lr.csv"),row.names=FALSE)
write.csv(data.frame(focal=focal,threshold=threshold,top_n=top_n,max_probability=mx),file.path(out,"parameters.csv"),row.names=FALSE)
write.csv(data.frame(interaction_name=lr),file.path(out,"selected_focal_lr.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
# 概率不是实测分子结合；无显著边留白，不补零。此脚本尚未实跑。
