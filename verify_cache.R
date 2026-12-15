r="outputs/Final_Audit/results/"
f=read.csv(paste0(r,"Phase56/folds1000.csv"))
paths=NULL
for(k in c('global','myeloid','mono','fibro')){
 a=subset(f,lineage==k)
 for(i in 0:1000){
 p=paste0(if(i<=100&&k!='global')'work/b/' else 'work/p56/',k,'_perm',i,'.rds')
 b=readRDS(p);paths=c(paths,p)
 d=a[3*i+1:3,]
 stopifnot(all(b$lineage==k),all(b$iteration==i),all(d$iteration==i),all(b$fold==d$fold),all(b$flag==d$flag),max(abs(b$auc-d$auc))<1e-12)
 }
}
cat(length(paths),"cache files OK\n")
readparts=function(pref,n)do.call(rbind,lapply(1:n,function(i)read.csv(paste0(pref,i,'.csv'))))
a=readparts('work/p56/main',740)
b=readparts('work/p56/budget',400);b$model="budget";b$lambda=NA_real_
u=readparts('work/p56/full',400)
q=rbind(subset(a,n==31&base==.1&delta==.1&model=='tissue'),u,b[,names(u)])
v=read.csv(paste0(r,'Phase56/primary_draws.csv'))
check=function(x,y){
 stopifnot(identical(names(x),names(y)),nrow(x)==nrow(y))
 for(k in names(x))if(!isTRUE(all.equal(x[[k]],y[[k]],tolerance=1e-12,check.attributes=FALSE)))stop(k)
 cat(nrow(x),'rows OK\n')
}
check(q,v)
check(readparts('work/cal100/',200),read.csv(paste0(r,'Calibration/refits.csv')))

