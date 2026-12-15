source("outputs/Phase1B/scripts/common.R")
suppressPackageStartupMessages({library(Scissor);library(pROC)})
k=commandArgs(TRUE)[1]; id=paste0(k,"_main")
z=rd(id);load(paste0("work/b/",id,".RData"))
n=sum(z$z$coef!=0)
if(n>0){
 q=reliability.test(X,Y,network,z$alpha,"binomial",n,n=100,nfold=3)
 null=vapply(q$AUC_test_back,mean,numeric(1))
 stopifnot(all(is.finite(null)))
 sv(q,paste0("test_",k))
 d=data.frame(lineage=k,auc=q$statistic,raw=q$p,corrected=(1+sum(null>=q$statistic))/101)
 print(d);wt(d,paste0("perm_",k))
}
