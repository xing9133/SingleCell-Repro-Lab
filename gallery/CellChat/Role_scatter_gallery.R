# 单条件显著 LR 表；也支持已完成推断的 CellChat V2 RDS
library(ggplot2)
input <- "results/cellchat_final.rds"
out <- "results/cellchat_scatter_gallery"
focal <- "Microglia"
pathway <- "CCL"
threshold <- .05
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(grepl("[.]csv$",input)) d <- read.csv(input) else {
 o <- readRDS(input); d <- CellChat::subsetCommunication(o,slot.name="net",thresh=threshold)
}
req <- c("source","target","interaction_name","pathway_name","prob","pval")
stopifnot(all(req %in% names(d)),!anyNA(d[req]),all(is.finite(d$prob)),all(d$prob>=0),all(is.finite(d$pval)),all(d$pval>=0&d$pval<=1),!anyDuplicated(d[c("source","target","interaction_name")]))
d <- d[d$prob>0&d$pval<threshold,req]
stopifnot(nrow(d)>0)
groups <- sort(unique(c(d$source,d$target)))
if(exists("o",inherits=FALSE)) groups <- levels(o@idents)
stopifnot(focal %in% groups)
summ <- function(x) {
 m <- xtabs(prob~source+target,transform(x,source=factor(source,levels=groups),target=factor(target,levels=groups)))
 k <- xtabs(~source+target,transform(x,source=factor(source,levels=groups),target=factor(target,levels=groups)))
 data.frame(cell=groups,outgoing=as.numeric(rowSums(m)),incoming=as.numeric(colSums(m)),count=as.numeric(rowSums(k)+colSums(k)))
}
a <- summ(d)
stopifnot(isTRUE(all.equal(sum(a$outgoing),sum(a$incoming))))
save <- function(p,id,w=8,h=6) {
 ggsave(file.path(out,paste0(id,".pdf")),p,width=w,height=h)
 ggsave(file.path(out,paste0(id,".png")),p,width=w,height=h,dpi=300)
}
base <- function(x) ggplot(x,aes(outgoing,incoming))+theme_classic()+labs(x="Outgoing probability sum",y="Incoming probability sum")
labels <- geom_text(aes(label=cell),check_overlap=TRUE,vjust=-.8,size=3)
save(base(a)+geom_point(aes(size=count,color=cell))+labels+guides(color="none"),"S01_global")
save(base(a)+geom_abline(slope=1,intercept=0,linetype=2,color="grey60")+geom_point(aes(color=cell==focal,size=count))+labels+coord_equal()+scale_color_manual(values=c("FALSE"="grey65","TRUE"="#B63B42"),guide="none"),"S02_focal")
save(base(a)+geom_vline(xintercept=median(a$outgoing),linetype=2)+geom_hline(yintercept=median(a$incoming),linetype=2)+geom_point(aes(size=count,color=cell))+labels+guides(color="none"),"S03_quadrants")
q <- d[d$pathway_name==pathway,]
if(nrow(q)) {
 b <- summ(q)
 save(base(b)+geom_point(aes(color=cell,size=count))+labels+guides(color="none")+ggtitle(pathway),"S04_pathway")
 write.csv(b,file.path(out,"source_pathway.csv"),row.names=FALSE)
}
p <- aggregate(prob~pathway_name,d,sum)
paths <- head(p$pathway_name[order(-p$prob)],6)
z <- do.call(rbind,lapply(paths,function(k) transform(summ(d[d$pathway_name==k,]),pathway=k)))
save(base(z)+geom_point(aes(color=cell==focal,size=count))+facet_wrap(~pathway)+scale_color_manual(values=c("FALSE"="grey65","TRUE"="#B63B42"),guide="none"),"S05_pathway_facets",12,8)
write.csv(a,file.path(out,"source_roles.csv"),row.names=FALSE)
write.csv(z,file.path(out,"source_facets.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
# 自环在发送与接收计数各计一次；概率求和不是中心性；中位数线不是显著性阈值。
