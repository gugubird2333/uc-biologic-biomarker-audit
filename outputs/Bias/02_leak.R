library(matrixStats)
set.seed(20261217)
w=function(x,i)write.csv(x,paste0("outputs/Bias/",i,".csv"),row.names=FALSE)
g=read.csv("outputs/Overlap/autosomes.csv",colClasses="character")$gene
D=read.csv("outputs/Bias/records.csv",colClasses=c(id="character"))
m=lapply(c(16879,73661),function(i)readRDS(paste0("work/processed/GSE",i,".rds")))
y=D$y;co=D$cohort
stopifnot(identical(D$id,unlist(lapply(m,colnames),use.names=FALSE)))
for(j in 1:2){
 a=readRDS(paste0("work/b/GSE",c(92415,206285)[j],".rds"));i=a$d$active==1
 stopifnot(identical(a$d$gsm,colnames(a$m)),!anyDuplicated(a$d$id[i]))
 m[[2+j]]=a$m[,i];y=c(y,a$d$y[i]);co=c(co,rep(2+j,sum(i)))
}
# Fixed unit-norm sample ranks. No between-sample centering, feature selection or tuning.
X=do.call(cbind,lapply(m,function(x)apply(x[g,],2,function(v){u=rank(v)-mean(seq_along(v));u/sqrt(sum(u^2))})))
K=crossprod(X);stopifnot(max(abs(diag(K)-1))<1e-10,ncol(K)==length(y),!anyNA(y))
auc=function(y,s){a=y==1;(sum(rank(s)[a])-sum(a)*(sum(a)+1)/2)/(sum(a)*sum(!a))}
# Ridge logistic objective: sum logistic losses + lambda/2 * ||beta||^2. Dual IRLS.
fit=function(tr,te,lambda=.01){
 Q=K[tr,tr];V=K[te,tr,drop=FALSE];b=y[tr];eta=rep(qlogis(mean(b)),length(b))
 for(it in 1:40){
  p=plogis(eta);wt=pmax(p*(1-p),1e-8);z=eta+(b-p)/wt
  C=solve(Q+diag(lambda/wt),cbind(z,1))
  intercept=sum(C[,1])/sum(C[,2]);u=C[,1]-C[,2]*intercept
  v=drop(Q%*%u)+intercept
  if(max(abs(eta-v))<1e-8)break
  eta=v
 }
 stopifnot(it<40,max(abs(lambda*u-b+plogis(v)))<1e-6)
 c(ridge=auc(y[te],drop(V%*%u)),centroid=auc(y[te],rowMeans(V[,b==1,drop=FALSE])-rowMeans(V[,b==0,drop=FALSE])))
}
labs=c(16879,73661,92415,206285)
T=NULL
for(i in 1:2)for(j in setdiff(1:4,i)){
 tr=which(co==i);te=which(co==j)
 T=rbind(T,data.frame(train=labs[i],test=labs[j],train_n=length(tr),test_n=length(te),t(fit(tr,te))))
}
print(T);w(T,"transfer")
draw=function(a,n) a[sample.int(length(a),n)]
run=function(rule,repno){
 exact=rule=="exact";stable=rule=="stable"
 if(exact){
  pool=which(co==3);te=c(draw(pool[y[pool]==0],10),draw(pool[y[pool]==1],10))
  leak=te;left=setdiff(pool,te)
  clean=c(draw(left[y[left]==0],15),draw(left[y[left]==1],15))
  levels=c(0,2,5,10,15,18,20)
 }else{
  pool=which(co==1);cand=which(duplicated(D[[rule]]))
  te=c(draw(cand[y[cand]==0],if(stable)2 else 3),draw(cand[y[cand]==1],if(stable)6 else 7))
  leak=match(D[[rule]][te],D[[rule]]);clean=setdiff(pool,leak)
  levels=if(stable)c(0,1,2,4,6,7,8) else c(0,1,2,5,7,9,10)
 }
 stopifnot(all(y[leak]==y[te]),!any(clean%in%leak))
 leak=sample(leak);ix=integer(length(leak))
 for(v in 0:1)ix[y[leak]==v]=draw(which(y[clean]==v),sum(y[leak]==v))
 score=t(sapply(levels,function(k){
  tr=clean;h=seq_len(k);tr[ix[h]]=leak[h]
  stopifnot(!anyDuplicated(tr),all(y[clean]==y[tr]),sum(tr%in%leak)==k)
  if(!exact)stopifnot(sum(D$mnn[te]%in%D$mnn[tr])==k)
  fit(tr,te)
 }))
 data.frame(rule,repno,train=length(clean),test=length(te),k=levels,fraction=levels/length(te),score,delta_ridge=score[,1]-score[1,1],delta_centroid=score[,2]-score[1,2])
}
L=do.call(rbind,lapply(c("mnn","stable","exact"),function(rule){
 print(rule);do.call(rbind,lapply(1:1000,function(i)run(rule,i)))
}))
w(L,"draws")
S=do.call(rbind,lapply(split(L,interaction(L$rule,L$k,drop=TRUE)),function(d){
 do.call(rbind,lapply(c("ridge","centroid"),function(model){
 v=d[[paste0("delta_",model)]]
 data.frame(d[1,c("rule","train","test","k","fraction")],model,B=nrow(d),mean_auc=mean(d[[model]]),mean_diff=mean(v),q025=quantile(v,.025),q975=quantile(v,.975),improved=mean(v>1e-9),unchanged=mean(abs(v)<1e-9))
 }))
}))
w(S,"leakage");print(S[S$model=="ridge",])
