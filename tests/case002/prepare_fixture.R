# Explicit synthetic tables only. No real CellChat inference or biological conclusions.
set.seed(123)
out <- "data/case002_fixture"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
groups <- paste0("fixture_c",1:8)
lineages <- paste0("fixture_L",1:5)
pairs <- paste0("fixture_LR",1:9)
path <- setNames(rep(paste0("fixture_path",1:3),each=3),pairs)
# Full grid then random sparse subset; preserve focal bidirectional pairs and self links.
d <- expand.grid(source=groups,target=groups,interaction_name=pairs,stringsAsFactors=FALSE)
d$pathway_name <- unname(path[d$interaction_name])
d$prob <- runif(nrow(d),.001,.12)
d$pval <- ifelse(runif(nrow(d))<.32,.01,.2)
d$pval[d$source==groups[1] & d$target %in% groups[1:3]] <- .01
d$pval[d$target==groups[1] & d$source %in% groups[1:3]] <- .01
m <- expand.grid(source=lineages,target=lineages,interaction_name=pairs,stringsAsFactors=FALSE)
m$pathway_name <- unname(path[m$interaction_name])
m$prob <- runif(nrow(m),.001,.15)
m$pval <- ifelse(runif(nrow(m))<.5,.01,.2)
write.csv(d,file.path(out,"subtype_interactions.csv"),row.names=FALSE)
write.csv(m,file.path(out,"lineage_interactions.csv"),row.names=FALSE)
write.csv(data.frame(group=groups),file.path(out,"subtype_groups.csv"),row.names=FALSE)
write.csv(data.frame(group=lineages),file.path(out,"lineage_groups.csv"),row.names=FALSE)
