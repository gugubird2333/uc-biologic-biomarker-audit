# Run from project root with Rscript run.R worker_index (1-based) workers
args=as.integer(commandArgs(TRUE))
library(Matrix);library(Rcpp);library(preprocessCore)
.libPaths(c("work/p56/lib",.libPaths()))
dll=dyn.load(file.path(.libPaths()[1],"Scissor/libs/x64/Scissor.dll"))
api=function(n)getNativeSymbolInfo(paste0("_Scissor_",n),dll)$address
net=api("NetLogC");cv=api("cvNetLogC")
for(expr in parse("outputs/Phase56/experiment.R")){
 if(startsWith(deparse(expr)[1],"simulate =")||startsWith(deparse(expr)[1],"simulate <-")){eval(expr);break}
}
stopifnot(exists("simulate",inherits=FALSE))
G=read.csv("outputs/pilot/frozen_signature.csv")$gene
pool=lapply(1:2,function(i)readRDS(paste0("work/p56/source",i,".rds")))
refs=lapply(1:2,function(i)readRDS(paste0("work/p56/tissue",i,".rds")))
body(simulate)=as.call(c(as.list(body(simulate))[1:which(grepl("^x = log1p|^x <- log1p",sapply(as.list(body(simulate)),function(z)deparse(z)[1])))[1]],list(quote(list(x=x,y=y,i=i)))))
obs=read.csv("outputs/Phase56/primary_draws.csv")
set.seed(123);fold=sample(rep(1:10,length=31))
graph=lapply(refs,function(z){
 O=rbind(0,cbind(0,z$net));diag(O)=0
 w=.Call(api(if(inherits(O,"dgCMatrix"))"OmegaSC" else "OmegaC"),O,rep(1,ncol(O)));w$loc=w$loc+1;w
})
fit=function(y,cvdo,bdo){
 y=as.double(y);a=c(0,rep(1,450))
 calc=function(l,auto).Call(net,X,y,.005,l,length(l),auto,a,a,W$Omega,W$loc,W$nadj,451L,31L,1e-7,100000L,1e-5)
 z=calc(.01^((0:99)/99),1L)
 v=z$lambda[seq_len(z$nlambda)];stopifnot(length(v)>0)
 stat=function(cf,flag){
  pos=cf[-1]>0;m=sum(my);k=sum(pos);h=sum(my&pos)
  c(pos=k,mypos=h,selected=sum(cf[-1]!=0),T=-phyper(h-1,m,450-m,k,lower.tail=FALSE,log.p=TRUE),flag=flag)
 }
 b=cc=rep(NA_real_,5)
 if(bdo){
  j=which.min(abs(pmax(colSums(z$Beta[,seq_along(v),drop=FALSE]!=0)-1,0)-45))
  b=stat(z$Beta[,j],z$flag[j])
 }
 if(cvdo){
  losses=sapply(1:10,function(i){
    te=fold==i
    u=.Call(cv,X[!te,],y[!te],.005,v,length(v),a,a,W$Omega,W$loc,W$nadj,451L,sum(!te),1e-7,100000L,X[te,],y[te],sum(te),1e-5)
    c(-2*u$LLF[seq_len(u$nlambda)],rep(NA_real_,length(v)-u$nlambda))
  })
  l=which.min(apply(losses,1,weighted.mean,w=as.numeric(table(fold)),na.rm=T))
  f=calc(v[l],0L);cc=stat(f$Beta[,1],f$flag[1])
 }
 rbind(tissue=cc,budget=b)
}
dir.create("work/cal100",showWarnings=FALSE)
for(id in c(seq(200,2,-2),seq(199,1,-2))){
 j=ceiling(id/2);sc=if(id%%2)"A" else "B"
 path=paste0("work/cal100/",id,".csv")
 if(file.exists(path)||!dir.create(paste0(path,".lock"),showWarnings=FALSE))next
 tm=system.time({
 d=simulate(j,31,.1,.1,sc);z=refs[[d$i]];my=z$meta$my;W=graph[[d$i]]
 mat=normalize.quantiles(cbind(d$x[rownames(z$x),],z$x));X=cbind(1,cor(mat[,1:31],mat[,-(1:31)]))
 stopifnot(ncol(X)==451,all(is.finite(X)),all(apply(X[,-1],2,sd)>0))
 o=fit(d$y,TRUE,TRUE)
 ref=obs[obs$j==j & obs$scenario==sc,];ref=ref[match(rownames(o),ref$model),]
 if(!all(o[,1]==ref$pos & o[,2]==ref$mypos & o[,3]==ref$pos+ref$neg & abs(exp(-o[,4])-ref$myP)<1e-9)){print(o);print(ref);stop("replication")}
 set.seed(921000+j);B=100L
 out=list(o);hits=c(0L,0L);done=c(FALSE,FALSE)
 for(h in seq_len(B)){
  u=fit(sample(d$y),!done[1],!done[2]);out[[h+1]]=u
  hits=hits+(!is.na(u[,4])&u[,4]>=o[,4]-1e-10);done=hits>=5
  if(all(done))break
 }
 a=do.call(rbind,out);colnames(a)=c("pos","mypos","selected","T","flag")
 a=data.frame(id,j,scenario=sc,split=d$i,model=rownames(o),iter=rep(0:h,each=2),a,row.names=NULL)
 stopifnot(all(na.omit(a$flag)==0))
 write.csv(a[!is.na(a$T),],path,row.names=FALSE)
 })
 unlink(paste0(path,".lock"),recursive=TRUE);cat(id,h,tm[3],"\n")
}



