if(dir.exists("work/ig2/lib")) .libPaths(c("work/ig2/lib",.libPaths()))
library(limma);library(matrixStats);library(BiocParallel)
if(file.exists("work/ig2/sva/R/ComBat.R")){
 source("work/ig2/sva/R/helper.R");source("work/ig2/sva/R/ComBat.R")
}else ComBat=sva::ComBat
path=if(file.exists("samples.csv")) "./" else "outputs/IG_pair_v3/"
a=subset(read.csv(paste0(path,"samples.csv")),cohort!="GSE73661");X=readRDS(paste0(path,"discovery.rds"))
stopifnot(identical(colnames(X),a$gsm))
genes=c("IGFBP5","C11orf96")
fits=list();vals=list();counts=list()
for(unit in c("patient","array"))for(drop in c(0,17,19,21)){
 keep=switch(as.character(drop),"0"=rep(TRUE,nrow(a)),"17"=a$match!="longitudinal","19"=!a$gsm%in%read.csv(paste0(path,"post_pairs.csv"))$baseline16879,"21"=!a$match%in%c("longitudinal","baseline_only"))
 stopifnot(all(a$cohort[!keep]=="GSE16879"),sum(!keep)==drop)
 d=a[keep,];M=X[,keep]
 if(unit=="patient"){
 k=paste(d$cohort,d$pid)
 M=sapply(unique(k),function(id)rowMeans(M[,k==id,drop=FALSE]))
 d=d[!duplicated(k),]
 stopifnot(sum(d$cohort=="GSE12251")==22,sum(d$cohort=="GSE16879")==24-drop)
 counts[[length(counts)+1]]=data.frame(drop,GSE12251=22,GSE16879=24-drop,n=nrow(d),NR=sum(d$group=="NR"),R=sum(d$group=="R"))
 }
 nr=as.numeric(d$group=="NR");batch=factor(d$cohort)
 z=model.matrix(~nr)
 for(method in c("ComBat_protected","ComBat_unprotected","batch_fixed")){
 N=if(method=="batch_fixed")M else ComBat(M,batch,mod=if(method=="ComBat_protected")z else NULL,BPPARAM=SerialParam())
 des=if(method=="batch_fixed")model.matrix(~nr+batch) else z
 fit=eBayes(lmFit(N,des))
 tab=topTable(fit,coef="nr",number=Inf,sort.by="none",confint=TRUE,adjust.method="BH")
 stopifnot(nrow(tab)==20845,all(is.finite(tab$P.Value)),max(abs(tab$adj.P.Val-p.adjust(tab$P.Value,"BH")))<1e-12)
 if(unit=="patient" && method=="ComBat_protected" && drop!=19) {
  write.csv(data.frame(gene=rownames(tab),P=tab$P.Value,q=tab$adj.P.Val),paste0(path,"BH_",drop,".csv"),row.names=FALSE)
 }
 h=tab[genes,]
 fits[[length(fits)+1]]=data.frame(unit,drop,method,n=nrow(d),NR=sum(nr),R=sum(1-nr),tested=nrow(tab),gene=genes,h[,c("logFC","CI.L","CI.R","P.Value","adj.P.Val")],pass=h$adj.P.Val<.05&abs(h$logFC)>=1)
 if(method=="ComBat_protected")vals[[length(vals)+1]]=data.frame(unit,drop,cohort=d$cohort,id=colnames(M),group=d$group,t(N[genes,]))
 }
}
write.csv(do.call(rbind,fits),paste0(path,"limma.csv"),row.names=FALSE)
write.csv(do.call(rbind,vals),paste0(path,"adjusted.csv"),row.names=FALSE)
write.csv(do.call(rbind,counts),paste0(path,"cohort_counts.csv"),row.names=FALSE)
capture.output(sessionInfo(),file=paste0(path,"session.txt"))




