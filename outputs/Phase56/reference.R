source("outputs/Phase1B/scripts/common.R")
suppressPackageStartupMessages(library(Seurat))
u=readRDS("outputs/UC_Seurat_v3.rds")
m=u[[]];m$my=ann(m$annotation)$myeloid;m$state=m$annotation=="Inflammatory monocytes"
stopifnot(nrow(m)==14274,sum(m$my)==970,sum(m$state)==195)
cnt=u@assays$RNA@counts
sets=list(c("UC1","UC3","UC5"),c("UC2","UC4","UC6"))
audit=NULL
for(i in 1:2){
 src=sets[[i]];dest=sets[[3-i]]
 set.seed(2080+i)
 ind=which(m$sample%in%dest)
 # Stratified proportional tissue sample and a separate myeloid sample, including rare strata.
 take=function(ix,n)unlist(lapply(split(ix,interaction(m$sample[ix],m$annotation[ix],drop=T)),function(a)a[sample.int(length(a),max(1,round(length(a)*n/length(ix))))]),use.names=F)
 tissue=take(ind,350);myeloid=take(ind[m$my[ind]],min(220,sum(m$my[ind])))
 pool=as.matrix(do.call(cbind,lapply(src,function(d)sapply(0:2,function(t){
  j=which(m$sample==d & (m$my+m$state)==t);stopifnot(length(j)>0)
  a=Matrix::rowSums(cnt[,j,drop=F]);a/sum(a)
 }))))
 for(k in c("tissue","myeloid")){
  ix=if(k=="tissue")tissue else myeloid
  s=subset(u,cells=colnames(u)[ix]);stopifnot(!any(s$sample%in%src))
  s=FindVariableFeatures(s,nfeatures=1500,verbose=F)
  s=ScaleData(s,verbose=F);s=RunPCA(s,npcs=20,verbose=F,seed.use=123)
  s=FindNeighbors(s,dims=1:15,verbose=F)
  g=VariableFeatures(s);g=g[Matrix::rowSums(s@assays$RNA@counts[g,]>0)>=3]
  x=as.matrix(s@assays$RNA@data[g,]);net=as.matrix(s@graphs$RNA_snn)
  diag(net)=0;net[]=as.numeric(net!=0)
  a=m[colnames(s),c("sample","annotation","my","state")]
  stopifnot(identical(colnames(x),rownames(net)),identical(rownames(a),colnames(x)),sum(a$state)>0)
  saveRDS(list(x=x,net=net,meta=a),paste0("work/p56/",k,i,".rds"))
  audit=rbind(audit,data.frame(split=i,source=paste(src,collapse="/"),reference=paste(dest,collapse="/"),model=k,cells=nrow(a),my=sum(a$my),state=sum(a$state),genes=length(g)))
 }
 saveRDS(pool,paste0("work/p56/source",i,".rds"))
}
print(audit);write.csv(audit,"outputs/Phase56/design.csv",row.names=F)
