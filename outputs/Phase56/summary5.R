source("outputs/Phase1B/scripts/common.R")
out="outputs/Phase56/"
S=Folds=NULL
for(k in c("global",panel)){
 if(k=="global"){
  z=readRDS("work/processed/fit.rds");nc=sum(z$Coefs!=0);a=z$para$alpha;N=length(z$Coefs)
  prev=readRDS("work/processed/perm.rds")
  old=rbind(as.numeric(prev$AUC_test_real),do.call(rbind,lapply(prev$AUC_test_back,as.numeric)))
 }else{
  z=rd(paste0(k,"_main"));nc=sum(z$z$coef!=0);a=z$alpha;N=nrow(z$z)
 }
 f=do.call(rbind,lapply(0:1000,function(i){
  path=paste0(if(i<=100&&k!="global")"work/b/" else "work/p56/",k,"_perm",i,".rds")
  readRDS(path)
 }))
 stopifnot(identical(as.integer(f$iteration),rep(0:1000,each=3)),all(f$fold==1:3),all(is.finite(f$auc)),all(f$lineage==k))
 if(k=="global")stopifnot(max(abs(as.numeric(t(old))-f$auc[1:303]))<1e-10)
 v=tapply(f$auc,f$iteration,mean)
 real=unname(v[1]);null=v[-1];cnt=sum(null>=real)
 ci=binom.test(cnt,1000)$conf.int
 S=rbind(S,data.frame(model=k,alpha=a,n=N,selected=nc,fraction=nc/N,observed=real,B=length(null),median=median(null),q95=unname(quantile(null,.95)),gt=sum(null>real),ties=sum(null==real),exceed=cnt,package_p=mean(null>real),p100=(1+sum(null[1:100]>=real))/101,p=(1+cnt)/1001,MC_lo=ci[1],MC_hi=ci[2],flagged=sum(f$flag!=0)))
 Folds=rbind(Folds,f)
}
S$BH=p.adjust(S$p,"BH");print(S)
wt(Folds,"folds1000");wt(S,"reliability1000")
wt(aggregate(auc~lineage+iteration,Folds,mean),"null1000")
writeLines(capture.output(sessionInfo()),paste0(out,"session.txt"))
