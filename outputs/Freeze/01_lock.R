source("outputs/Phase1B/scripts/common.R")
out="outputs/Freeze/"
sig=c(list(global=read.csv("outputs/pilot/frozen_signature.csv")$gene),rd("signatures"),
      list(Arijs5=c("TNFRSF11B","STC1","PTGS2","IL13RA2","IL11"),TREM1="TREM1"))
for(n in panel)stopifnot(identical(sig[[n]],read.csv(paste0("outputs/Phase1B/signature_",n,".csv"))$gene))
pan=c("CTSS","CSF1R","ITGAM","SPI1","CD163")
oldpan=c("LYZ","AIF1","LST1","TYROBP","FCER1G","CTSS")
s=c(sig,list(Pan5=pan));genes=unique(unlist(sig))
stopifnot(all(lengths(sig)==c(30,30,30,30,5,1)),length(genes)==109,!any(pan%in%genes),all(sapply(s,anyDuplicated)==0))
namesets=names(s)
tab=do.call(rbind,lapply(namesets,function(n)data.frame(score=n,gene=s[[n]],direction=1,weight=1/length(s[[n]]),role=if(n=="Pan5")"abundance_proxy" else if(n=="fibro")"exploratory" else if(n%in%c("Arijs5","TREM1"))"literature_rescore" else "derived")))
wt(tab,"locked_genes")
overlap=function(L) {a=outer(names(L),names(L),Vectorize(function(i,j)length(intersect(L[[i]],L[[j]]))));colnames(a)=names(L);data.frame(panel=names(L),a)}
wt(overlap(s),"score_overlap")
P=rd("probes");ids=function(g)unique(setdiff(na.omit(P$entrez[P$gene%in%g]),""))
excluded=unique(c(genes,pan,exclude))
ban=unique(c(excluded,P$gene[P$entrez%in%ids(excluded)]))
stopifnot(!length(intersect(ids(genes),ids(pan))))
old=rownames(readRDS("work/reaudit/ref.rds")$ref)
wt(data.frame(gene=ban,signature=ban%in%genes,proxy=ban%in%pan,former_NNLS=ban%in%old,former_proxy=ban%in%oldpan),"exclusions")
print(intersect(old,genes));print(intersect(oldpan,genes))
cov=NULL
for(k in c("GSE23597","GSE16879","GSE73661","GSE92415","GSE206285")){
 m=if(k%in%c("GSE92415","GSE206285"))rd(k)$m else readRDS(paste0("work/processed/",k,".rds"))
 for(n in namesets){
  missing=setdiff(s[[n]],rownames(m))
  if(k!="GSE73661")stopifnot(!length(missing))
  cov=rbind(cov,data.frame(cohort=k,score=n,total=length(s[[n]]),covered=sum(s[[n]]%in%rownames(m)),missing=paste(missing,collapse="|")))
 }
}
wt(cov,"coverage");print(subset(cov,total!=covered))
saveRDS(list(scores=sig,proxy=pan,ban=ban,version="v1",direction="higher = adverse hypothesis",rank="mean average rank divided by platform matrix row count"),paste0(out,"scores_v1.rds"))
