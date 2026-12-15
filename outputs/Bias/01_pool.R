set.seed(20261215)
w=function(x,i)write.csv(x,paste0("outputs/Bias/",i,".csv"),row.names=FALSE)
q=read.csv("outputs/Overlap/target.csv",colClasses="character")
b=readRDS("work/processed/baseline.rds")
sig=read.csv("outputs/pilot/frozen_signature.csv")$gene
m=lapply(c(16879,73661),function(i)readRDS(paste0("work/processed/GSE",i,".rds")))
g=Reduce(intersect,list(sig,rownames(m[[1]]),rownames(m[[2]])))
stopifnot(length(g)==29,setdiff(sig,g)=="MS4A7")
score=function(x,g)apply(x,2,function(z)mean(rank(z)[g])/length(z))
D=do.call(rbind,lapply(1:2,function(i){
 a=b[b$gse==c("GSE16879","GSE73661")[i],]
 stopifnot(identical(a$patient,colnames(m[[i]])))
 s=score(m[[i]],g)
 data.frame(id=a$patient,cohort=i,y=a$NR,rank29=s,z=as.numeric(scale(s)),key=paste(i,a$patient,sep="_"))
}))
for(k in c("stable","mnn")){
 a=q[as.logical(q[[k]]),];i=match(a$id1,D$id);j=match(a$id2,D$id)
 stopifnot(!anyNA(c(i,j)),all(D$y[i]==D$y[j]),!anyDuplicated(j))
 D[[k]]=D$key;D[[k]][j]=D$key[i]
}
stopifnot(length(unique(D$stable))==30,length(unique(D$mnn))==26)
w(D,"records")
auc=function(y,s){a=y==1;(sum(rank(s)[a])-sum(a)*(sum(a)+1)/2)/(sum(a)*sum(!a))}
A=D$cohort==1
full=score(m[[1]],sig)
stopifnot(auc(D$y[A],full)==.8515625)
w(data.frame(gse=c(16879,16879,73661),genes=c(30,29,29),auc=c(auc(D$y[A],full),auc(D$y[A],D$z[A]),auc(D$y[!A],D$z[!A]))),"coverage")
# Cluster sandwich: identical small-sample correction when each row is a cluster.
analyze=function(d,cl,label,B=10000){
 u=unique(cl);K=length(u);n=nrow(d)
 f=glm(y~z+factor(cohort),data=d,family=binomial)
 X=model.matrix(f);F=vcov(f);U=rowsum(X*resid(f,type="response"),cl)
 se=sqrt((F%*%crossprod(U)%*%F)[2,2]*K/(K-1)*(n-1)/(n-ncol(X)))
 v=unname(coef(f)[2]);ci=v+c(-1,1)*qt(.975,K-1)*se
 # Stratify by outcome at the independent unit level. AUC includes cross-platform comparisons.
 J=match(cl,u);Y=d$y[match(u,cl)];stopifnot(all(Y[J]==d$y))
 pos=which(Y==1);neg=which(Y==0)
 M=outer(d$z[d$y==1],d$z[d$y==0],"-");M=(M>0)+.5*(M==0)
 wt=function(ix)rmultinom(B,length(ix),rep(1,length(ix)))[match(J[J%in%ix],ix),,drop=F]
 P=wt(pos);N=wt(neg)
 boot=colSums(P*(M%*%N))/(colSums(P)*colSums(N))
 lim=unname(quantile(boot,c(.025,.975)))
 data.frame(scenario=label,rows=n,units=K,NR_units=sum(Y),auc=mean(M),lo=lim[1],hi=lim[2],width=diff(lim),auc_se=sd(boot),OR=exp(v),OR_lo=exp(ci[1]),OR_hi=exp(ci[2]),logOR_se=se,p=2*pt(-abs(v/se),K-1),converged=f$converged)
}
out=analyze(D,D$key,"naive")
for(k in c("stable","mnn")){
 out=rbind(out,analyze(D,D[[k]],paste0(k,"_cluster")))
 for(i in 1:2){
  a=D[order(D$cohort!=i),];a=a[!duplicated(a[[k]]),]
  out=rbind(out,analyze(a,a$key,paste0(k,"_keep",i)))
 }
}
print(out);w(out,"pool")
# Random direction of removal for each pair, frozen scoring scale.
R=do.call(rbind,lapply(c("stable","mnn"),function(k){
 ids=split(seq_len(nrow(D)),D[[k]])
 data.frame(rule=k,auc=replicate(2000,{i=vapply(ids,function(j)j[sample.int(length(j),1)],integer(1));auc(D$y[i],D$z[i])}))
}))
w(R,"retention");print(by(R$auc,R$rule,quantile,c(.025,.5,.975)))
