out <- "results/case001_fixture"
pdfs <- c(file.path(out,"Figure2_Combined.pdf"),file.path(out,"Panels",paste0("Figure2",LETTERS[1:12],".pdf")))
for (path in pdfs) {
  stopifnot(file.exists(path),file.info(path)$size>1000,rawToChar(readBin(path,"raw",n=4))=="%PDF")
}
d <- read.csv(file.path(out,"Source_Data/D_sample_proportions.csv"))
stopifnot(all(abs(tapply(d$pct,d$sample,sum)-100)<1e-6))
de <- read.csv(file.path(out,"Source_Data/F_DE.csv"))
stopifnot(nrow(de)>0,all(abs(de$delta_pct-100*(de$pct.1-de$pct.2))<1e-8))
ct <- read.csv(file.path(out,"Source_Data/I_scores.csv"))
orig <- read.csv("data/case001_fixture/cytotrace2.csv")
stopifnot(isTRUE(all.equal(ct$score,orig$score[match(ct$cell_id,orig$cell_id)])))
pt <- read.csv(file.path(out,"Source_Data/J_pseudotime_all.csv"))
stopifnot(nrow(pt)==nrow(ct),all(pt$finite),all(read.csv(file.path(out,"parameters.csv"))$fixture))
cat("PASS: 12 panels + combined PDF; sample proportions, DE, score alignment; explicit test fixture.\n")
