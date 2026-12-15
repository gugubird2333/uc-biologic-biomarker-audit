rdw=function(n)read.csv(paste0(out,n,".csv"))
r=subset(rdw("joint"),method=="ML");v=rdw("cv");ff=rdw("folds")
B=alt=inc=NULL
for(e in ep){
 o=cohort(e);d=o$d
 for(t in tracks){
  for(s in scores){
   a=subset(r,endpoint==e&track==t&score==s)
   b=subset(v,endpoint==e&track==t&score==s)
   stopifnot(identical(a$term,c("active","placebo","interaction")),abs(a$OR[1]/a$OR[2]-a$OR[3])<1e-7)
   ci=function(i)sprintf("%.2f (%.2f-%.2f)",a$OR[i],a$lo[i],a$hi[i])
   B=rbind(B,data.frame(endpoint=e,track=t,score=s,active=ci(1),active_q=a$BH[1],placebo=ci(2),placebo_q=a$BH[2],interaction=ci(3),interaction_p=a$p[3],interaction_q=a$BH[3],base_auc=b$AUC-b$dAUC,cv_auc=b$AUC,delta_auc=b$dAUC,delta_brier=b$dBrier))
  }
  for(s in sn){
   d$x=d[[paste0("z_",s)]];d$m=d[[paste0("z_",t)]]
   fit=glm(if(e==ep[1]) y~x*active+m+mayo else y~x*active+m,d,family=binomial())
   stopifnot(fit$converged)
   for(term in c("active","placebo","interaction")){
    l=(names(coef(fit))=="x")*(term!="interaction")+(names(coef(fit))=="x:active")*(term!="placebo")
    bet=sum(l*coef(fit));se=sqrt(drop(l%*%vcov(fit)%*%l))
    alt=rbind(alt,data.frame(endpoint=e,track=t,score=s,term,OR=exp(bet),lo=exp(bet-1.96*se),hi=exp(bet+1.96*se),p=2*pnorm(-abs(bet/se))))
   }
  }
 }
 # Direct redundancy check: same held-out subjects and same calibration as the main analysis
 i=d$active==1;d=d[i,];x=o$x[,i];y=d$y
 for(h in 1:30){
  f=subset(ff,endpoint==e&repno==h);stopifnot(identical(d$gsm,f$gsm))
  pred=matrix(NA_real_,nrow(d),2,dimnames=list(NULL,tracks))
  for(k in 1:5){
   tr=which(f$fold!=k);te=which(f$fold==k)
   M=estimate(ref$ref,x,ref$prior,train=tr)[,"Myeloid"]
   Z=cbind(NNLS=M,Pan5=d$Pan5,G=d$global,W=d$West20)
   Z=scale(Z,center=colMeans(Z[tr,]),scale=apply(Z[tr,],2,sd))
   for(t in tracks){
    X=cbind(1,Z[,c(t,"G","W")]);if(e==ep[1])X=cbind(X,d$mayo)
    fit=glm.fit(X[tr,],y[tr],family=binomial())
    stopifnot(fit$converged,fit$rank==ncol(X))
    pred[te,t]=drop(X[te,]%*%fit$coefficients)
   }
  }
  for(t in tracks)inc=rbind(inc,data.frame(endpoint=e,track=t,repno=h,AUC=auc(y,pred[,t]),Brier=mean((y-plogis(pred[,t]))^2)))
 }
}
alt$q_exploratory=ave(alt$p,alt$track,alt$term,alt$endpoint==ep[3],FUN=function(x)p.adjust(x,"BH"))
wt(alt,"variants");wt(B,"benchmark");wt(inc,"paired_cv")
m=aggregate(cbind(AUC,Brier)~endpoint+track,inc,mean)
for(s in c("global","West20")){
 u=subset(v,score==s);j=match(paste(m$endpoint,m$track),paste(u$endpoint,u$track))
 m[[paste0("dAUC_vs_",s)]]=m$AUC-u$AUC[j]
 m[[paste0("dBrier_vs_",s)]]=m$Brier-u$Brier[j]
}
wt(m,"redundancy");print(m,digits=4)
old=read.csv("outputs/Phase4/joint.csv")
a=merge(r,subset(old,method=="ML"),by=c("endpoint","track","score","term"))
stopifnot(nrow(a)==108,max(abs(log(a$OR.x[a$track=="Pan5"]/a$OR.y[a$track=="Pan5"])))<1e-8)
wt(a,"vs_original")
print(aggregate(interaction_q~track,subset(B,endpoint!=ep[3]),min))

