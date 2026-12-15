source("outputs/Phase1B/scripts/common.R")
source("outputs/Freeze/nnls.R")
suppressPackageStartupMessages(library(Seurat))
out="outputs/Freeze/";lock=readRDS(paste0(out,"scores_v1.rds"));u=readRDS("outputs/UC_Seurat_v3.rds")
k=u$annotation;f=ann(k)
type=rep(NA_character_,length(k))
type[f$myeloid]="Myeloid";type[f$fibro]="Stroma"
type[grepl("endothelium|Pericytes",k,ignore.case=T)]="Vascular"
type[grepl("(^PC |Plasmablast)",k)]="Plasma"
type[grepl("B cell",k)]="B"
type[grepl("^Mast",k)]="Mast"
type[grepl("CD4|CD8|T cells|Tregs|ThF|gd IEL|^DN |^NK|ILC3|MAIT",k)]="T_NK"
type[grepl("colonocyte|epithelium|BEST4|Goblet|progenitor|Cycling TA|Paneth|Tuft|Enteroendocrine",k,ignore.case=T)]="Epithelium"
print(table(type,useNA="ifany"));print(unique(k[is.na(type)]))
stopifnot(sum(type=="Myeloid",na.rm=T)==970,sum(type=="Stroma",na.rm=T)==648)
wt(unique(data.frame(annotation=k,group=type)),"reference_types")
labels=sort(unique(na.omit(type)));ds=sort(unique(u$sample))
cnt=u@assays$RNA@counts
genes=setdiff(intersect(rownames(cnt),rd("probes")$gene),lock$ban)
genes=genes[!grepl("^(MT-|RPS[0-9]|RPL[0-9]|IG[HKL]|TR[ABDG][VJ]|HBA|HBB|MALAT1$)",genes)]
ref=lapply(ds,function(d){
 sapply(labels,function(t){
  ix=which(type==t&u$sample==d)
  if(!length(ix))return(setNames(rep(NA_real_,length(genes)),genes))
  x=Matrix::rowSums(cnt[genes,ix,drop=F]);1e6*x/sum(u$nCount[ix])
 })
})
pick=function(i){
 b=apply(simplify2array(ref[i]),1:2,mean,na.rm=T)
 sy=lapply(seq_along(labels),function(j){
  r=b[,j];other=apply(b[,-j],1,max)
  sc=log2((r+5)/(other+5));ok=r>=40&sc>1
  head(names(sort(sc[ok],decreasing=T)),40)
 })
 names(sy)=labels;stopifnot(all(lengths(sy)>=5))
 m=b[unlist(sy),];list(m=m,sy=sy)
}
prior=as.numeric(prop.table(table(factor(type,levels=labels))))
names(prior)=labels;z=pick(1:6);stopifnot(!any(rownames(z$m)%in%lock$ban),!anyDuplicated(rownames(z$m)),qr(z$m)$rank==8);wt(data.frame(group=labels,prior=prior,markers=lengths(z$sy)),"prior");print(lengths(z$sy));saveRDS(list(ref=z$m,prior=prior),paste0(out,"reference_v1.rds"))
wt(data.frame(gene=rownames(z$m),group=rep(labels,lengths(z$sy)),z$m),"reference")
set.seed(20261214)
sim=do.call(rbind,lapply(1:6,function(i){
 mm=pick(setdiff(1:6,i))$m;stopifnot(!any(rownames(mm)%in%lock$ban))
 mat=ref[[i]][rownames(mm),]
 w=matrix(rgamma(800,shape=rep(prior*18,100)),8)
 w[is.na(mat[1,]),]=0;mat[is.na(mat)]=0
 w=sweep(w,2,colSums(w),"/")
 y=mat%*%w+0.1
 v=estimate(mm,y,prior)
 data.frame(donor=ds[i],true=w[labels=="Myeloid",],est=v[,"Myeloid"])
}))
wt(sim,"simulation");print(by(sim,sim$donor,function(x)c(cor(x$true,x$est),mean(abs(x$true-x$est)))))



