out <- "results/case002_fixture"
src <- file.path(out,"Source_Data")
pdfs <- c(file.path(out,"Figure5_Combined.pdf"),file.path(out,"Panels",paste0("Figure5",LETTERS[1:6],".pdf")))
for (p in pdfs) stopifnot(file.exists(p),file.info(p)$size>1000,rawToChar(readBin(p,"raw",n=4))=="%PDF")
s <- read.csv(file.path(src,"filtered_subtype_interactions.csv"))
roles <- read.csv(file.path(src,"A_roles.csv"))
stopifnot(abs(sum(roles$outgoing)-sum(s$prob))<1e-9,
          abs(sum(roles$incoming)-sum(s$prob))<1e-9,
          sum(roles$n_edges)==2*nrow(s))
c <- read.csv(file.path(src,"C_pathway_strength.csv"))
stopifnot(all(c$relative>=0 & c$relative<=1+1e-9),all(abs(tapply(c$relative,c$pathway,max)-1)<1e-9))
d <- read.csv(file.path(src,"D_all_contributions.csv"))
stopifnot(all(abs(tapply(d$relative,list(d$direction,d$pathway_name),sum)-1)<1e-9))
e <- read.csv(file.path(src,"E_chord_edges.csv"))
b <- read.csv(file.path(src,"F_directional_bubbles.csv"))
focal <- read.csv(file.path(out,"parameters.csv"))$focal
stopifnot(all(e$source==focal | e$target==focal),
          all(b$source==focal | b$target==focal),
          all(b$source[b$direction==paste(focal,"-> partner")]==focal),
          all(b$target[b$direction==paste("partner ->",focal)]==focal),
          all(b$prob>0),isTRUE(read.csv(file.path(out,"parameters.csv"))$fixture))
cat("PASS: 6 PDF panels + combined; direction, sums, relative strength, contribution denominators.\n")
