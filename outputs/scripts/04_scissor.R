options(Seurat.object.assay.version="v3")
suppressPackageStartupMessages({library(Scissor);library(pROC)})
b=readRDS("work/processed/baseline.rds")
z=b[b$gse=="GSE23597",]
m=readRDS("work/processed/GSE23597.rds")
s=readRDS("work/processed/pilot.rds")
stopifnot(identical(colnames(m),z$patient),all(z$NR%in%0:1),!anyDuplicated(z$patient))
use=intersect(rownames(m),rownames(s)[Matrix::rowSums(s@assays$RNA@counts>0)>=10])
s=subset(s,features=use)
stopifnot(length(use)>5000,identical(colnames(s),colnames(s@graphs$RNA_snn)))
m=m[use,];y=z$NR
cat("Genes",length(use),"cells",ncol(s),"\n")
grid=c(.005,.01,.02,.05,.1,.2,.4,.8)
cache="work/processed/Scissor_cache.RData"
fits=list();tab=NULL
for(i in seq_along(grid)){
 a=grid[i]
 fit=Scissor(m,s,y,tag=c("R","NR"),alpha=a,family="binomial",Save_file=cache,Load_file=if(i==1)NULL else cache)
 if(i==1){
  load(cache)
  stopifnot(identical(rownames(X),z$patient),identical(colnames(X),colnames(s)),identical(Y,as.numeric(y)),all(is.finite(X)))
  write.csv(data.frame(percentile=names(quantile(X)),rho=as.numeric(quantile(X)),genes=length(use)), "outputs/pilot/correlations.csv",row.names=FALSE)
  rm(Expression_bulk,Expression_cell)
  # Keep the dense matrix returned by this Scissor build for compatibility with LogL0.
  stopifnot(is.matrix(network))
  save(X,Y,network,file=cache,compress=FALSE)
  gc()
 }
 pos=length(fit$Scissor_pos);neg=length(fit$Scissor_neg)
 frac=(pos+neg)/ncol(s)
 tab=rbind(tab,data.frame(alpha=a,lambda=fit$para$lambda,pos,neg,total=ncol(s),fraction=frac))
 print(tab);fits[[i]]=fit
 write.csv(tab,"outputs/pilot/alpha.csv",row.names=F)
 if(frac>=.05&&frac<=.20)break
}
# First eligible alpha. If none, closest non-empty run is descriptive only.
ii=which.min(ifelse(tab$fraction==0,Inf,pmax(.05-tab$fraction,tab$fraction-.20,0)))
fit=fits[[ii]]
saveRDS(fit,"work/processed/fit.rds")
cs=s[[]][,c("sample","annotation","nCount","nFeature","percentMT")]
cs$cell=rownames(cs);cs$coef=fit$Coefs;cs$class=ifelse(cs$coef>0,"Scissor+",ifelse(cs$coef<0,"Scissor-","background"))
stopifnot(setequal(cs$cell[cs$coef>0],fit$Scissor_pos))
write.csv(cs,"outputs/pilot/cells.csv",row.names=F,fileEncoding="UTF-8")
saveRDS(cs,"work/processed/classes.rds");print(table(cs$sample,cs$class))
if(!sum(cs$coef!=0))stop("No cells selected. Do not test a null model.")

