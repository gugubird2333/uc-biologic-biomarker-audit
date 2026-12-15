# Independent cross-check on the first shuffled label vector for each direction and scenario
for(expr in parse("outputs/Calibration/full.R")){
 if(grepl("^for .id in",deparse(expr)[1]))break
 eval(expr)
}
suppressPackageStartupMessages(library(Scissor))
ans=NULL
for(j in 1:2)for(sc in c("A","B")){
 d=simulate(j,31,.1,.1,sc);z=refs[[d$i]];my=z$meta$my
 mat=normalize.quantiles(cbind(d$x[rownames(z$x),],z$x));X=cor(mat[,1:31],mat[,-(1:31)])
 set.seed(921000+j);y=sample(d$y)
 ap=function(...) Scissor:::APML1(X,y,family="binomial",alpha=.005,penalty="Net",Omega=z$net,...)
 set.seed(123);f=ap(nlambda=100,nfolds=10)
 co=ap(lambda=f$lambda.min)$Beta[-1,1]
 set.seed(123);g=ap(nlambda=100);cb=g$Beta[-1,which.min(abs(g$fit$nzero-45))]
 a=read.csv(paste0("work/cal/",2*j-(sc=="A"),".csv"))
 for(m in c("tissue","budget")){
  cf=if(m=="tissue")co else cb
  z0=a[a$model==m & a$iter==1,]
  stopifnot(nrow(z0)==1,sum(cf>0)==z0$pos,sum(cf!=0)==z0$selected,sum(cf>0&my)==z0$mypos)
  ans=rbind(ans,z0)
 }
}
write.csv(ans,"outputs/Calibration/APIcheck.csv",row.names=FALSE)
print(ans)

