# 两个独立推断、同物种同数据库同参数的 CellChat LR CSV
library(ggplot2)
inputs <- c(Control="control_lr.csv",Disease="disease_lr.csv")
out <- "results/cellchat_comparison_gallery"
threshold <- .05
top_n <- 20L
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(length(inputs)==2,!is.null(names(inputs)),!anyDuplicated(names(inputs)))
req <- c("source","target","interaction_name","pathway_name","prob","pval")
read_lr <- function(f) {
 d <- read.csv(f)
 stopifnot(all(req %in% names(d)),!anyNA(d[req]),all(is.finite(d$prob)),all(d$prob>=0),all(is.finite(d$pval)),all(d$pval>=0&d$pval<=1),!anyDuplicated(d[c("source","target","interaction_name")]))
 d[d$pval<threshold&d$prob>0,req]
}
a <- read_lr(inputs[1]); b <- read_lr(inputs[2])
stopifnot(nrow(a)>0,nrow(b)>0)
# 此处只比较两表均出现的细胞群；未出现的群不视为零。
groups <- intersect(unique(c(a$source,a$target)),unique(c(b$source,b$target)))
stopifnot(length(groups)>=2)
a <- a[a$source %in% groups&a$target %in% groups,]
b <- b[b$source %in% groups&b$target %in% groups,]
stopifnot(nrow(a)>0,nrow(b)>0)
key <- req[1:4]
x <- merge(a[c(key,"prob")],b[c(key,"prob")],by=key,all=TRUE,suffixes=c("_A","_B"))
x$observed_A <- !is.na(x$prob_A); x$observed_B <- !is.na(x$prob_B)
# 0 仅用于描述通过筛选的网络总量；缺失边不作真实零或统计显著差异。
x$A <- ifelse(x$observed_A,x$prob_A,0); x$B <- ifelse(x$observed_B,x$prob_B,0)
x$delta <- x$B-x$A
x$pair <- paste(x$source,x$target,sep=" -> ")
x$state <- ifelse(x$observed_A&x$observed_B,"Both",ifelse(x$observed_A,"A only","B only"))
save <- function(p,id,w=9,h=6) {
 p <- p+theme_bw(base_size=10)+labs(subtitle=paste("A:",names(inputs)[1]," | B:",names(inputs)[2],"; descriptive"))
 ggsave(file.path(out,paste0(id,".pdf")),p,width=w,height=h)
 ggsave(file.path(out,paste0(id,".png")),p,width=w,height=h,dpi=300)
}
total <- data.frame(condition=names(inputs),count=c(nrow(a),nrow(b)),strength=c(sum(a$prob),sum(b$prob)))
save(ggplot(total,aes(condition,count,fill=condition))+geom_col(),"M01_counts")
save(ggplot(total,aes(condition,strength,fill=condition))+geom_col(),"M02_strength")
p <- aggregate(cbind(A,B,delta)~pathway_name,x,sum)
p <- head(p[order(-abs(p$delta)),],top_n)
save(ggplot(p,aes(reorder(pathway_name,delta),delta,fill=delta>0))+geom_col()+coord_flip(),"M03_pathway_delta")
q <- aggregate(delta~source+target,x,sum)
lim <- max(abs(q$delta)); if(lim==0) lim<-1
save(ggplot(q,aes(source,target,fill=delta))+geom_tile()+scale_fill_gradient2(low="#315C9C",mid="white",high="#B63B42",limits=c(-lim,lim))+theme(axis.text.x=element_text(angle=45,hjust=1)),"M04_network_delta")
save(ggplot(x,aes(A,B,color=state))+geom_point(alpha=.6)+geom_abline(slope=1,intercept=0,linetype=2)+coord_equal(),"M05_lr_scatter")
z <- head(x[order(-abs(x$delta)),],top_n)
save(ggplot(z,aes(pair,interaction_name,color=delta,size=abs(delta)))+geom_point()+scale_color_gradient2(low="#315C9C",mid="grey90",high="#B63B42")+theme(axis.text.x=element_text(angle=60,hjust=1)),"M06_lr_delta",12,8)
s <- as.data.frame(table(x$state)); names(s)<-c("state","count")
save(ggplot(s,aes(state,count,fill=state))+geom_col(),"M07_detected_overlap")
write.csv(x,file.path(out,"source_comparison.csv"),row.names=FALSE)
write.csv(total,file.path(out,"source_totals.csv"),row.names=FALSE)
write.csv(q,file.path(out,"source_network_delta.csv"),row.names=FALSE)
write.csv(data.frame(group=groups),file.path(out,"shared_groups.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
# 非样本级统计检验；不得将概率差异或仅一组检出称为显著差异。细胞组成与推断参数可能影响结果。
