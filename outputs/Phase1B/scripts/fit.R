source("outputs/Phase1B/scripts/common.R")
suppressPackageStartupMessages({library(Scissor);library(pROC)})
u=readRDS("outputs/UC_Seurat_v3.rds")
b=readRDS("work/processed/baseline.rds");b=b[b$gse=="GSE23597",];bulk=readRDS("work/processed/GSE23597.rds")
stopifnot(ncol(u)==14274,identical(colnames(bulk),b$patient))
flags=ann(u$annotation);print(colSums(flags))
one=function(k,mode){
 id=paste(k,mode,sep="_");cat(id,"\n")
 sub=flags[[k]]&u$percentMT<switch(mode,mt10=10,mt15=15,25)
 s=subset(u,cells=colnames(u)[sub])
 s=FindVariableFeatures(s,nfeatures=2000,verbose=FALSE)
 s$depth=log1p(s$nCount)
 s=ScaleData(s,vars.to.regress=if(mode=="adjust")c("depth","percentMT") else NULL,verbose=FALSE)
 s=RunPCA(s,npcs=25,verbose=FALSE,seed.use=20261214);s=FindNeighbors(s,dims=1:20,verbose=FALSE)
 genes=intersect(rownames(bulk),rownames(s)[Matrix::rowSums(s@assays$RNA@counts>0)>=10])
 s=subset(s,features=genes);stopifnot(identical(colnames(s),colnames(s@graphs$RNA_snn)))
 cache=paste0("work/b/",id,".RData")
 if(mode=="main")grid=c(.005,.01,.02,.05,.1,.2,.4,.8) else grid=rd(paste0(k,"_main"))$alpha
 tab=NULL;fits=list()
 for(i in seq_along(grid)){
  f=Scissor(bulk[genes,],s,b$NR,tag=c("R","NR"),alpha=grid[i],family="binomial",Save_file=cache,Load_file=if(i==1)NULL else cache)
  if(i==1){load(cache);stopifnot(all(is.finite(X)),identical(rownames(X),b$patient),identical(colnames(X),colnames(s)));rm(Expression_bulk,Expression_cell);save(X,Y,network,file=cache)}
  fits[[i]]=f
  frac=mean(f$Coefs!=0)
  tab=rbind(tab,data.frame(lineage=k,mode=mode,alpha=grid[i],lambda=f$para$lambda,n=ncol(s),genes=length(genes),rho=median(X),pos=sum(f$Coefs>0),neg=sum(f$Coefs<0),fraction=frac))
  if(frac>=.05&&frac<=.20)break
 }
 j=which.min(ifelse(tab$fraction==0,Inf,pmax(0,.05-tab$fraction,tab$fraction-.2)))
 tab$chosen=seq_len(nrow(tab))==j;print(tab)
 z=s[[]][,c("sample","annotation","nCount","nFeature","percentMT")];z$cell=rownames(z);z$coef=fits[[j]]$Coefs;z$lineage=k;z$mode=mode
 sv(list(tab=tab,z=z,alpha=grid[j]),id)
}
args=commandArgs(TRUE)
for(mode in c("main","mt15","mt10","adjust"))for(k in if(length(args))args else panel){if(!file.exists(paste0("work/b/",k,"_",mode,".rds")))one(k,mode);gc()}
