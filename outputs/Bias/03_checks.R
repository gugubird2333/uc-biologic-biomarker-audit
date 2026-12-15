library(matrixStats)
set.seed(20261218)
D=read.csv("outputs/Bias/records.csv",colClasses=c(id="character"))
# Mean of two within-cohort AUCs, equal weights, same cluster draw across cohorts.
Z=do.call(rbind,lapply(c("key","stable","mnn"),function(k){
 u=unique(D[[k]]);J=match(D[[k]],u);Y=D$y[match(u,D[[k]])]
 W=matrix(0,length(u),10000)
 for(v in 0:1){idx=which(Y==v);W[idx,]=rmultinom(10000,length(idx),rep(1,length(idx)))}
 boot=0;point=0
 for(i in 1:2){
  a=which(D$cohort==i&D$y==1);b=which(D$cohort==i&D$y==0)
  A=W[J[a],];B=W[J[b],]
  M=outer(D$z[a],D$z[b],"-");M=(M>0)+.5*(M==0)
  point=point+.5*mean(M)
  boot=boot+.5*colSums(A*(M%*%B))/(colSums(A)*colSums(B))
 }
 ci=quantile(boot,c(.025,.975),na.rm=T)
 data.frame(key=k,point,lo=ci[1],hi=ci[2],width=diff(ci),valid=sum(is.finite(boot)))
}))
print(Z);write.csv(Z,"outputs/Bias/within.csv",row.names=FALSE)
source("outputs/Overlap/common.R")
# Reuse the definitions only, no full-data runs.
expr=parse("outputs/Bias/02_leak.R")
for(e in expr)if(as.character(e[[1]])[1]=="="&&as.character(e[[2]])[1]%in%c("auc","fit","draw","run"))eval(e)
m=lapply(c(16879,73661),function(i)readRDS(paste0("work/processed/GSE",i,".rds")))
co=D$cohort;y=D$y;G=read.csv("outputs/Overlap/autosomes.csv",colClasses="character")
R=NULL
for(i in 0:1){
 ix=as.integer(G$chr)%%2==i;g=G$gene[ix];q=pairsM(m[[1]],m[[2]])
 a=match(q$id1,D$id);b=match(q$id2,D$id)
 ok=q$mnn & D$mnn[a]==D$mnn[b]
 print(c(sum(q$mnn),sum(ok),sum(y[a[ok]]==0)))
 # Match only on one chromosome set, no requirement for replication by the other.
 ok=q$mnn & y[a]==y[b]
 D$mnn=D$key;D$mnn[b[ok]]=D$key[a[ok]]
 X=do.call(cbind,lapply(m,function(x)apply(x[G$gene[!ix],],2,function(v){u=rank(v)-mean(seq_along(v));u/sqrt(sum(u^2))})))
 K=crossprod(X)
 C=do.call(rbind,lapply(1:1000,function(j)run("mnn",j)))
 R=rbind(R,data.frame(match_parity=i,matching_genes=sum(ix),model_genes=sum(!ix),pairs=sum(q$mnn),eligible=sum(ok),aggregate(cbind(ridge,centroid,delta_ridge,delta_centroid)~fraction,C,mean)))
 D=read.csv("outputs/Bias/records.csv",colClasses=c(id="character"))
}
print(R);write.csv(R,"outputs/Bias/disjoint.csv",row.names=FALSE)
