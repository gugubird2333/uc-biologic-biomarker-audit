source("outputs/Phase1B/scripts/common.R")
.libPaths(c("work/p56/lib",.libPaths()))
suppressPackageStartupMessages({library(Scissor);library(preprocessCore);library(pROC)})
args=as.integer(commandArgs(TRUE));worker=args[1];nw=args[2]
rd5=function(a,i)readRDS(paste0("work/p56/",a,i,".rds"))
G=read.csv("outputs/pilot/frozen_signature.csv")$gene
pool=lapply(1:2,function(i)rd5("source",i))
refs=lapply(1:2,function(i)list(tissue=rd5("tissue",i),myeloid=rd5("myeloid",i)))
enrich=function(pos,tag){
 a=sum(pos&tag);b=sum(pos&!tag);c=sum(!pos&tag);d=sum(!pos&!tag)
 c(or=(a+.5)*(d+.5)/((b+.5)*(c+.5)),p=phyper(a-1,a+c,b+d,a+b,lower.tail=FALSE))
}
fitone=function(z,x,y,k){
 g=rownames(z$x);n=length(y);v=normalize.quantiles(cbind(x[g,],z$x))
 X=cor(v[,1:n],v[,-(1:n)]);stopifnot(all(is.finite(X)))
 rownames(X)=paste0("S",1:n);colnames(X)=colnames(z$x)
 a=if(k=="tissue").005 else .8
 set.seed(123)
 f=if(k=="myeloid") Scissor:::APML1(X,y,family="binomial",penalty="Net",alpha=a,Omega=z$net,nlambda=25,nfolds=3,rlambda=.1) else Scissor:::APML1(X,y,family="binomial",penalty="Net",alpha=a,Omega=z$net,nlambda=100,nfolds=min(10,n))
 stopifnot(length(f$lambda.min)==1,is.finite(f$lambda.min))
 b=Scissor:::APML1(X,y,family="binomial",penalty="Net",alpha=a,Omega=z$net,lambda=f$lambda.min)
 cf=as.numeric(b$Beta[-1,1]);pos=cf>0;my=z$meta$my;state=z$meta$state
 stopifnot(length(cf)==length(my),all(is.finite(cf)))
 e=enrich(pos,my);h=enrich(pos[my],state[my])
 data.frame(model=k,alpha=a,lambda=f$lambda.min,cells=length(cf),pos=sum(pos),neg=sum(cf<0),flag=b$flag[1],fraction=mean(cf!=0),mypos=sum(my&pos),statepos=sum(pos&state),myOR=if(k=="tissue")e[1] else NA,myP=if(k=="tissue")e[2] else NA,stateOR=h[1],stateP=h[2],recall=mean(pos[state]),other=mean(pos[my&!state]),row.names=NULL)
}
simulate=function(j,n,base,delta,scenario){
 i=1+(j-1)%%2;p=pool[[i]]
 set.seed(561000+j+1000*n)
 y=sample(c(rep(1,round(n*7/31)),rep(0,n-round(n*7/31))))
 # Same nuisance variables across all four scenarios.
 D=matrix(rgamma(n*3,5),3);D=sweep(D,2,colSums(D),"/")
 my=runif(n,.25,1.75)*base+if(scenario%in%c("B","D"))delta*y else 0
 state=runif(n,.10,.30)+if(scenario%in%c("C","D")).40*y else 0
 W=do.call(rbind,lapply(1:3,function(h)rbind(1-my,my*(1-state),my*state)*rep(D[h,],each=3)))
 stopifnot(max(abs(colSums(W)-1))<1e-10,min(W)>=0)
 prob=p%*%W
 count=vapply(1:n,function(h)as.integer(rmultinom(1,1000000,prob[,h])),integer(nrow(p)))
 rownames(count)=rownames(p)
 x=log1p(count)
 score=apply(x,2,function(u)mean(rank(u)[G])/length(u))
 stopifnot(!anyNA(score))
 # Partial association with known RNA fraction, expressed as a score difference.
 f0=summary(lm(scale(score)~y))$coef["y",];f1=summary(lm(scale(score)~y+my))$coef["y",]
 z=refs[[i]]
 result=do.call(rbind,lapply(names(z),function(k)fitone(z[[k]],x,y,k)))
 data.frame(j,split=i,n,base,delta,scenario,dMy=mean(my[y==1])-mean(my[y==0]),dState=mean(state[y==1])-mean(state[y==0]),crude=f0[1],rawP=f0[4],adj=f1[1],adjP=f1[4],result,row.names=NULL)
}
grid=rbind(data.frame(j=1:100,n=31,base=.1,delta=.1,scenario=rep("A",100)),data.frame(j=1:100,n=31,base=.1,delta=.1,scenario="B"),data.frame(j=1:100,n=31,base=.1,delta=.1,scenario="C"),data.frame(j=1:100,n=31,base=.1,delta=.1,scenario="D"),
expand.grid(j=1:20,n=c(31,60,120),base=c(.05,.1),delta=c(.05,.1,.2),scenario="B",stringsAsFactors=FALSE))
grid=unique(grid);rownames(grid)=NULL
write1=function(i){
 path=paste0("work/p56/main",i,".csv")
 if(file.exists(path))return()
 t=system.time(z<-do.call(simulate,grid[i,]))
 write.csv(z,path,row.names=FALSE);cat(i,t[3],"\n")
}
if(worker==0)write.csv(grid,"outputs/Phase56/grid.csv",row.names=FALSE)
if(worker<0)for(i in c(1,101,201,301,403))write1(i) else for(i in seq(worker+1,nrow(grid),by=nw))write1(i)

