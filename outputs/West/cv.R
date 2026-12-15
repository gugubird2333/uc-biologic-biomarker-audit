set.seed(20261219)
metric=function(y,p){
 stopifnot(all(is.finite(p)))
 fit=glm.fit(cbind(1,p),y,family=binomial());stopifnot(fit$converged)
 c(AUC=auc(y,p),Brier=mean((plogis(p)-y)^2),intercept=unname(fit$coefficients[1]),slope=unname(fit$coefficients[2]))
}
# 30 repeats, common stratified test folds for both tracks and all scores.
allcv=folds=NULL
for(e in ep){
 o=cohort(e);i=o$d$active==1;d=o$d[i,];x=o$x[,i];y=d$y
 cat(e,nrow(d),"\n")
 for(repno in 1:30){
  fold=ave(y,y,FUN=function(a)sample(rep(1:5,length.out=length(a))))
  folds=rbind(folds,data.frame(endpoint=e,gsm=d$gsm,repno,fold))
  pred=array(NA_real_,c(length(y),8,2),dimnames=list(NULL,c("base",scores),tracks))
  for(f in 1:5){
   tr=which(fold!=f);te=which(fold==f)
   my=estimate(ref$ref,x,ref$prior,train=tr)[,"Myeloid"]
   Z=cbind(NNLS=my,Pan5=d$Pan5,as.matrix(d[,scores]))
   Z=scale(Z,center=colMeans(Z[tr,]),scale=apply(Z[tr,],2,sd))
   for(t in tracks){
    base=cbind(1,Z[,t]);if(e==ep[1])base=cbind(base,d$mayo)
    for(s in c("base",scores)){
     X=if(s=="base")base else cbind(base,Z[,s])
     fit=glm.fit(X[tr,],y[tr],family=binomial())
     stopifnot(fit$converged,fit$rank==ncol(X))
     pred[te,s,t]=drop(X[te,]%*%fit$coefficients)
    }
   }
  }
  for(t in tracks){
   met=t(apply(pred[,,t],2,function(v)metric(y,v)))
   allcv=rbind(allcv,data.frame(endpoint=e,track=t,repno,score=rownames(met),met,dAUC=met[,1]-met[1,1],dBrier=met[,2]-met[1,2],row.names=NULL))
  }
 }
}
stopifnot(identical(folds$gsm,read.csv("outputs/Phase4/folds.csv")$gsm),all(folds$fold==read.csv("outputs/Phase4/folds.csv")$fold));wt(allcv,"cv_repeats");wt(folds,"folds")
s=do.call(rbind,lapply(split(allcv,interaction(allcv$endpoint,allcv$track,allcv$score)),function(v){
 stopifnot(nrow(v)==30)
 data.frame(v[1,c("endpoint","track","score")],as.list(colMeans(v[,5:10])),p025=quantile(v$dAUC,.025),p975=quantile(v$dAUC,.975),AUCbetter=sum(v$dAUC>0),BrierBetter=sum(v$dBrier<0))
}))
wt(s,"cv");print(subset(s,track=="NNLS"&endpoint!=ep[3]),digits=3)
writeLines(capture.output(sessionInfo()),paste0(out,"session.txt"))
