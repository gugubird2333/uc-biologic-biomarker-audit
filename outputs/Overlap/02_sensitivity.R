library(matrixStats)
list2env(readRDS("work/overlap/core.rds"),.GlobalEnv)
source("outputs/Overlap/common.R")
residM=function(m,i){
 t=b[b$gse==paste0("GSE",i),];stopifnot(identical(colnames(m),t$patient))
 for(q in split(seq_len(ncol(m)),t$response))m[,q]=m[,q]-rowMeans(m[,q])
 m
}
same=function(m)m$mnn&d$mnn&m$id2==d$id2
q=pairsM(residM(x,16879),residM(y,73661));q$same=same(q)
chr=read.csv("outputs/Overlap/autosomes.csv",colClasses="character")
stopifnot(identical(chr$gene,g));full=g
for(i in 1:22){g=full[chr$chr!=as.character(i)];q[[paste0("drop",i)]]=same(pairsM(x,y))}
g=full;print(colSums(q[,5:ncol(q)]));w(q,"sensitivity")
set.seed(20261216)
z=std(y)
N=do.call(rbind,lapply(1:500,function(i)statsM(pairsM(t1[,sample.int(ncol(t1),24)],y))))
w(N,"platform_draws")
for(v in list(N,read.csv("outputs/Overlap/negative_draws.csv"))){
 print(apply(v,2,quantile,c(0,.025,.5,.975,1)));print(colSums(sweep(as.matrix(v),2,as.numeric(statsM(d)),">=")))
}
