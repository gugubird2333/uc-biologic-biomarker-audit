source("outputs/Phase1B/scripts/common.R")
.libPaths(c("work/b/lib",.libPaths()))
suppressPackageStartupMessages({library(Scissor);library(pROC);library(progress)})
args=as.integer(commandArgs(TRUE));worker=args[1];cores=args[2]
# Same indices, RNG and fit calls as Scissor 2.0.0 test_logit. Distribute independent iterations.
for(k in panel){
 id=paste0(k,"_main");load(paste0("work/b/",id,".RData"))
 z=rd(id);nc=sum(z$z$coef!=0);a=z$alpha
 set.seed(2);i1=sample(cut(seq(sum(Y==1)),breaks=3,labels=F));i2=sample(cut(seq(sum(Y==0)),breaks=3,labels=F))
 for(i in seq(worker,100,by=cores)){
 path=paste0("work/b/",k,"_perm",i,".rds")
 if(file.exists(path))next
 y=Y;if(i>0){set.seed(i+100);y=sample(Y);names(y)=rownames(X)}
 aucs=numeric(3);flags=numeric(3)
 for(j in 1:3){
  idx=c(which(y==1)[i1==j],which(y==0)[i2==j])
  set.seed(123)
  fit=Scissor:::APML1(X[-idx,],y[-idx],family="binomial",penalty="Net",alpha=a,Omega=network,nlambda=100)
  stopifnot(!is.null(fit$fit))
  l=which.min(abs(fit$fit$nzero-nc))
  cf=as.numeric(fit$Beta[2:(ncol(X)+1),l])
  score=1/(1+exp(-X[idx,]%*%cf-fit$Beta[1,l]))[,1]
  aucs[j]=as.numeric(roc(y[idx],score,direction="<",quiet=T)$auc)
  flags[j]=fit$flag[l]
 }
 saveRDS(data.frame(lineage=k,iteration=i,fold=1:3,auc=aucs,flag=flags),path)
 cat(k,i,mean(aucs),"\n")
 }
}
