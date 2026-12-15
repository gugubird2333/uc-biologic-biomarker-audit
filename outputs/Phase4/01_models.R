source("outputs/Phase4/common.R")
R=Q=A=NULL
for(e in ep){
 o=cohort(e);d=o$d
 for(t in tracks)for(s in scores){
 d$score=d[[paste0("z_",s)]];d$abundance=d[[paste0("z_",t)]]
 adj=if(e==ep[1])"abundance+mayo" else "abundance"
 f=as.formula(paste("y~score*active+",adj))
 for(a in 0:1){
  h=d[d$active==a,]
  q=glm(y~score,h,family=binomial())
  if(t=="NNLS"){
   rr=pROC::roc(h$y,h$score,direction="<",levels=0:1,quiet=T)
   ci=as.numeric(pROC::ci.auc(rr,method="delong"))
   A=rbind(A,data.frame(gse=o$g,endpoint=e,score=s,active=a,n=nrow(h),events=sum(h$y),auc=ci[2],lo=ci[1],hi=ci[3]))
  }
  for(m in c("crude","separate")){
   if(m=="crude"&&t=="Pan5")next
   fit=if(m=="crude")q else glm(as.formula(paste("y~score+",adj)),data=h,family=binomial())
   stopifnot(fit$converged)
   b=summary(fit)$coef["score",]
   Q=rbind(Q,data.frame(endpoint=e,score=s,track=if(m=="crude")"none" else t,method=m,active=a,n=nrow(h),events=sum(h$y),OR=exp(b[1]),lo=exp(b[1]-1.96*b[2]),hi=exp(b[1]+1.96*b[2]),p=b[4],VIF=if(m=="crude")1 else 1/(1-summary(lm(as.formula(paste("score~",adj)),h))$r.squared)))
  }
 }
 fit=glm(f,d,family=binomial());X=model.matrix(fit)
 stopifnot(fit$converged,fit$rank==ncol(X))
 F=firth(X,d$y);u=as.numeric(colnames(X)=="score");v=as.numeric(colnames(X)=="score:active")
 stopifnot(sum(u)==1,sum(v)==1)
 for(m in c("ML","Firth"))for(b in c("active","placebo","interaction")){
  L=switch(b,active=u+v,placebo=u,interaction=v)
  bet=if(m=="ML")coef(fit) else F$b;V=if(m=="ML")vcov(fit) else F$V
  est=sum(L*bet);se=sqrt(drop(L%*%V%*%L));ix=switch(b,active=d$active==1,placebo=d$active==0,interaction=rep(TRUE,nrow(d)))
  R=rbind(R,data.frame(gse=o$g,endpoint=e,track=t,score=s,method=m,term=b,n=sum(ix),events=sum(d$y[ix]),OR=exp(est),lo=exp(est-1.96*se),hi=exp(est+1.96*se),p=2*pnorm(-abs(est/se))))
 }
 }}
R$BH=ave(R$p,R$term,R$method,R$track,R$endpoint==ep[3],FUN=function(x)p.adjust(x,"BH"))
R$BH_trial=ave(R$p,R$term,R$method,R$track,R$endpoint,FUN=function(x)p.adjust(x,"BH"))
stopifnot(nrow(R)==216,nrow(A)==36,all(is.finite(R$OR)))
wt(R,"joint");wt(Q,"separate");wt(A,"auc")
print(subset(R,method=="ML"&track=="NNLS"&endpoint!=ep[3]&term!="placebo",select=c(endpoint,score,term,OR,lo,hi,p,BH)),digits=3)
print(subset(R,term=="interaction"&p<.1),digits=3)
