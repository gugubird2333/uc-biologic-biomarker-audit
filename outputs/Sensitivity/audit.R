source("outputs/Phase4/common.R")
out="outputs/Sensitivity/"
a=read.csv("outputs/Phase56/primary_draws.csv")
stopifnot(all(abs(a$fraction-(a$pos+a$neg)/a$cells)<1e-10),all(table(a$model,a$scenario)==100))
report=function(x){
 p=100*x$fraction;q=quantile(p,c(.25,.5,.75),names=FALSE)
 data.frame(model=x$model[1],scenario=x$scenario[1],split=if(length(unique(x$split))==1)x$split[1] else 0,n=nrow(x),Q1=q[1],median=q[2],Q3=q[3],IQR=diff(q[c(1,3)]),zero=sum(p==0),in_range=sum(p>=5&p<=20),above=sum(p>20))
}
I=rbind(do.call(rbind,lapply(split(a,a[c("model","scenario")]),report)),do.call(rbind,lapply(split(a,a[c("model","scenario","split")]),report)))
wt(I,"IQR_pct");print(I[1:12,],digits=4)
R=NULL;F=NULL
for(e in ep){
 d=cohort(e)$d
 for(t in tracks)for(s in scores)for(df in 1:3){
 d$x=d[[paste0("z_",t)]];d$score=d[[paste0("z_",s)]]
 f=as.formula(paste("y~score*active+",if(df==1)"x" else "splines::ns(x,df=df)",if(e==ep[1])"+mayo" else ""))
 warn=FALSE;fit=withCallingHandlers(glm(f,data=d,family=binomial()),warning=function(w){warn<<-TRUE;message(e," ",s," ",t," df=",df," ",conditionMessage(w))});stopifnot(fit$converged,fit$rank==length(coef(fit)))
 X=model.matrix(fit);u=as.numeric(colnames(X)=="score");v=as.numeric(colnames(X)=="score:active")
 if(df==1)base=fit
 pNL=if(df>1) pchisq(base$deviance-fit$deviance,df-1,lower.tail=FALSE) else NA_real_
 if(warn){Q=qr(X);Tmat=solve(qr.R(Q));fitF=firth(qr.Q(Q),d$y)}
 for(term in c("active","placebo","interaction")){
 l=switch(term,active=u+v,placebo=u,interaction=v)
 b=sum(l*coef(fit));se=sqrt(drop(l%*%vcov(fit)%*%l))
 if(warn){a=drop(l%*%Tmat);bb=sum(a*fitF$b);ss=sqrt(drop(a%*%fitF$V%*%a));F=rbind(F,data.frame(endpoint=e,track=t,score=s,df,term,OR=exp(bb),lo=exp(bb-1.96*ss),hi=exp(bb+1.96*ss),p=2*pnorm(-abs(bb/ss))))}
 R=rbind(R,data.frame(endpoint=e,track=t,score=s,df,term,warn,OR=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se),p=2*pnorm(-abs(b/se)),pNL))
 }}}
R$q=ave(R$p,R$term,R$df,R$track,R$endpoint==ep[3],FUN=function(x)p.adjust(x,"BH"))
old=subset(read.csv("outputs/Phase4/joint.csv"),method=="ML")
check=merge(old,subset(R,df==1),by=c("endpoint","track","score","term"))
stopifnot(nrow(check)==108,max(abs(log(check$OR.x/check$OR.y)))<1e-7)
wt(R,"splines");wt(F,"Firth_check")
print(aggregate(cbind(p,q)~track+df,subset(R,term=="interaction"&endpoint!=ep[3]),min))
print(subset(R,endpoint==ep[2]&term=="active"&score%in%c("global","Arijs5"),select=c(track,score,df,OR,lo,hi,p,q,pNL)),digits=3)
print(subset(R,df==3&term=="active"&q<.05,select=c(endpoint,track,score,OR,q)))


