source("outputs/Phase4/common.R")
out="outputs/West/"
core=strsplit("IL1B IL1A IL6 IL11 CSF2 CSF3 IFNG IL17A IL22 CXCL1 CXCL2 CXCL3 CXCL5 CXCL6 CXCL8 CCL2 CCL3 CCL4 CXCL9 CXCL10 CXCL11"," ")[[1]]
L=readRDS("outputs/Freeze/scores_v1.rds")
P=readRDS("work/b/probes.rds")
ids=function(g) unique(na.omit(P$entrez[P$gene%in%g & P$entrez!=""]))
M=rownames(ref$ref)
g=c(core,"OSM","OSMR")
a=data.frame(gene=g,role=c(rep("Fig2a",21),"Fig2b_extra","receptor_check"),probes=sapply(g,function(k)paste(P$probe[P$gene==k],collapse="|")),reference=g%in%M,Pan5=g%in%L$proxy)
for(k in scores)a[[k]]=g%in%L$scores[[k]]
for(i in c(23597,16879,73661,92415,206285)){
 nm=paste0("GSE",i)
 a[[nm]]=g%in%rownames(if(i>90000)readRDS(paste0("work/b/",nm,".rds"))$m else readRDS(paste0("work/processed/",nm,".rds")))
}
wt(a,"coverage")
use=core[core%in%a$gene[a$GSE92415&a$GSE206285]]
stopifnot(identical(setdiff(core,use),"CCL3"),!any(a$Pan5),all(a$GSE92415[22:23]&a$GSE206285[22:23]))
sn=c("West20","West21plus","OSM","OSMR")
genes=list(West20=use,West21plus=c(use,"OSM"),OSM="OSM",OSMR="OSMR")
wt(do.call(rbind,lapply(sn,function(s)data.frame(score=s,gene=genes[[s]],direction=1,weight=1/length(genes[[s]])))),"lock")
remove=union(intersect(M,g),intersect(M,P$gene[P$entrez%in%ids(g)]))
stopifnot(setequal(remove,c("CXCL6","IL22","IL17A")),!length(intersect(ids(L$proxy),ids(g))))
ref$ref=ref$ref[!M%in%remove,,drop=F]
stopifnot(!length(intersect(ids(rownames(ref$ref)),ids(c(g,L$ban)))),qr(ref$ref)$rank==8)
wt(data.frame(gene=rownames(ref$ref),ref$ref),"reference289")
wt(data.frame(group=names(ref$prior),prior=ref$prior),"prior")
baseCohort=cohort;environment(baseCohort)=list2env(list(ref=readRDS("outputs/Freeze/reference_v1.rds")),parent=globalenv())
corr=qc=NULL;all=list()
for(i in 1:2){
 o=baseCohort(ep[i]);d=o$d
 x=readRDS(paste0("work/b/",o$g,".rds"))$m
 stopifnot(identical(colnames(x),d$gsm))
 ranks=apply(x,2,function(v)rank(v,ties.method="average")/length(v))
 S=sapply(c(L$scores,genes),function(g)colMeans(ranks[g,,drop=F]))
 stopifnot(max(abs(S[,scores]-as.matrix(d[,scores])))<1e-10)
 d[sn]=as.data.frame(S[,sn]);d[paste0("z_",sn)]=as.data.frame(scale(S[,sn]))
 new=estimate(ref$ref,o$x,ref$prior)[,"Myeloid"]
 qc=rbind(qc,data.frame(gse=o$g,n=nrow(d),rho=cor(new,d$Myeloid,method="spearman"),max_change=max(abs(new-d$Myeloid)),median_change=median(abs(new-d$Myeloid))))
 d$NNLS=new;d$z_NNLS=as.numeric(scale(new))
 C=cor(d[,c(scores,sn,"Pan5","NNLS")],method="spearman")
 corr=rbind(corr,data.frame(gse=o$g,score=rownames(C),C,row.names=NULL))
 wt(d[,c("gsm",sn,"NNLS","Pan5")],o$g)
 o$d=d;all[[i]]=o
}
wt(qc,"QC");wt(corr,"correlations")
cohort=function(e){
 o=all[[if(e==ep[1])1 else 2]]
 if(e==ep[3]){
  o$d$y=o$d$mh;ok=!is.na(o$d$y);o$d=o$d[ok,];o$x=o$x[,ok]
 }
 o
}
orig=scores;scores=c(scores,sn[1])

