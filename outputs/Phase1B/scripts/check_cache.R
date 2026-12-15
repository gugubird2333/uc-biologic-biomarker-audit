source("outputs/Phase1B/scripts/common.R")
a=commandArgs(TRUE)[1]
if(a=="cache").libPaths(c("work/b/lib",.libPaths()))
suppressPackageStartupMessages(library(Scissor))
print(find.package("Scissor"))
for(k in panel){
 load(paste0("work/b/",k,"_main.RData"))
 set.seed(2);i1=sample(cut(seq(7),breaks=3,labels=F));i2=sample(cut(seq(24),breaks=3,labels=F))
 idx=c(which(Y==1)[i1==1],which(Y==0)[i2==1])
 print(system.time(f<-Scissor:::APML1(X[-idx,],Y[-idx],family="binomial",penalty="Net",alpha=.8,Omega=network,nlambda=100)))
 sv(f,paste0(a,k))
}
