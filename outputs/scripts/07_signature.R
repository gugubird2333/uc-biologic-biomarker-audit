options(Seurat.object.assay.version="v3")
suppressPackageStartupMessages(library(Seurat))
s=readRDS("work/processed/pilot.rds")
cs=readRDS("work/processed/classes.rds")
stopifnot(identical(colnames(s),cs$cell),any(cs$coef>0))
w=read.csv("outputs/pilot/enrichment.csv",encoding="UTF-8")
m=readRDS("work/processed/GSE23597.rds")
x=s@assays$RNA@counts
# First FDR-qualified state with enough paired donor pools. If absent use explicitly exploratory global positive signal.
pool=function(k){
 ok=if(is.na(k))rep(TRUE,nrow(cs)) else cs$annotation==k
 pairs=lapply(split(which(ok),cs$sample[ok]),function(i){
  a=i[cs$coef[i]>0];b=i[cs$coef[i]<=0]
  if(min(length(a),length(b))<5)return(NULL)
  cpm=function(j){u=Matrix::rowSums(x[,j,drop=F]);log2(1+1e6*u/sum(u))}
  cpm(a)-cpm(b)
 })
 do.call(cbind,Filter(Negate(is.null),pairs))
}
for(k in c(w$annotation[w$pass],NA_character_)){
 d=pool(k);if(!is.null(d)&&ncol(d)>=3)break
}
stopifnot(!is.null(d),ncol(d)>=3)
ok=rownames(d)%in%rownames(m)&!grepl("^(MT-|RPS[0-9]|RPL[0-9])",rownames(d))&rowMeans(d>0)>=.75&rowMeans(d)>0
ranked=sort(rowMeans(d)[ok],decreasing=T)
stopifnot(length(ranked)>=10)
genes=head(names(ranked),30)
out=data.frame(state=if(is.na(k))"global_exploratory" else k,gene=genes,mean_delta=ranked[genes],d[genes,,drop=F])
write.csv(out,"outputs/pilot/frozen_signature.csv",row.names=F)
print(head(out))

