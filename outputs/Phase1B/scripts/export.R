source("outputs/Phase1B/scripts/common.R")
trials=setNames(lapply(c("GSE92415","GSE206285"),rd),c("GSE92415","GSE206285"))
for(g in names(trials)){
 z=trials[[g]];d=read.csv(paste0(out,g,"_scores.csv"))
 stopifnot(identical(d$gsm,colnames(z$m)),identical(z$d$id,d$id),!anyDuplicated(d$id))
 trials[[g]]$d=d
}
fit=setNames(lapply(panel,function(k)rd(paste0(k,"_main"))),panel)
stopifnot(length(intersect(unlist(rd("signatures")),rownames(rd("ref")$ref)))==0)
path=paste0(out,"Phase1B.rds")
saveRDS(list(trials=trials,signatures=rd("signatures"),reference=rd("ref"),discovery=fit),path)
test=readRDS(path)
print(sapply(test$trials,function(z)dim(z$m)))
print(sapply(test$discovery,function(z)nrow(z$z)))
