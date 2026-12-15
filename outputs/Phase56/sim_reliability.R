# Fixed-size reliability at the first 20 paired seeds per core condition.
for(expr in parse("outputs/Phase56/experiment.R")){
 if(grepl("^if \\(worker == 0",deparse(expr)[1]))break
 eval(expr)
}
fitone=function(z,x,y,k){
 if(k=="myeloid")return(NULL)
 g=rownames(z$x);n=length(y);v=normalize.quantiles(cbind(x[g,],z$x))
 X=cor(v[,1:n],v[,-(1:n)])
 set.seed(2);i1=sample(cut(seq(sum(y==1)),breaks=3,labels=F));i2=sample(cut(seq(sum(y==0)),breaks=3,labels=F))
 nc=main$pos[1]+main$neg[1];B=99
 if(!nc)return(data.frame(selected=0,observed=NA_real_,exceed=NA_integer_,p=NA_real_,flags=0L))
 f=0;vals=numeric(B+1)
 for(h in 0:B){
  Y=y
  if(h>0){set.seed(100+h);Y=sample(y)}
  au=numeric(3)
  for(r in 1:3){
   j=c(which(Y==1)[i1==r],which(Y==0)[i2==r])
   set.seed(123)
   fit=Scissor:::APML1(X[-j,],Y[-j],family="binomial",penalty="Net",alpha=.005,Omega=z$net,nlambda=100)
   l=which.min(abs(fit$fit$nzero-nc))
   cf=as.numeric(fit$Beta[-1,l])
   pr=1/(1+exp(-X[j,]%*%cf-fit$Beta[1,l]))[,1]
   au[r]=as.numeric(roc(Y[j],pr,direction="<",quiet=T)$auc)
   f=f+as.integer(fit$flag[l]!=0)
  }
  vals[h+1]=mean(au)
 }
 exceed=sum(vals[-1]>=vals[1])
 data.frame(selected=nc,observed=vals[1],exceed=exceed,p=(1+exceed)/(B+1),flags=f)
}
jobs=which(grid$n==31&grid$base==.1&grid$delta==.1&grid$j<=20)
for(id in jobs[seq(worker+1,length(jobs),by=nw)]){
 path=paste0("work/p56/rel",id,".csv")
 if(file.exists(path))next
 src=paste0("work/p56/main",id,".csv")
 while(!file.exists(src))Sys.sleep(5)
 main=read.csv(src);stopifnot(nrow(main)==2,main$model[1]=="tissue")
 t=system.time(z<-do.call(simulate,grid[id,]))
 stopifnot(abs(z$crude-main$crude[1])<1e-9)
 write.csv(z,path,row.names=FALSE);cat(id,t[3],z$p,"\n")
}
