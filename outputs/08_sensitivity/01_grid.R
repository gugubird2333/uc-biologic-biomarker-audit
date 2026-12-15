source('outputs/08_overlap/02_compare.R')
out='outputs/08_sensitivity/'
cache='work/bench9/'
grid=data.frame(bonf=c(.01,.05,.1,.25,.5,.75,1,rep(NA,5)),tail=c(c(.01,.05,.1,.25,.5,.75,1)/552,.005,.01,.025,.05,.10),label=c('b01','b05','b10','b25','default','b75','b100','t005','t010','t025','t050','t100'))
scan1=function(i){
 z=if(i<0)m[[1-i]] else list(l[,ix[[i]][[1]]],r[,ix[[i]][[2]]])
 ids=lapply(z,colnames)
 es=lapply(1:2,function(j){u=z[[j]];colnames(u)=paste0(c('L','R')[j],seq_len(ncol(u)));ExpressionSet(u)})
 names(es)=c('left','right')
 old=readRDS(paste0(root,'res',i,'.rds'))
 ans=lapply(1:2,function(j){
  cm=doppelgangR::corFinder(es,use.ComBat=j==1,method='pearson')
  stopifnot(length(cm)==552,all(is.finite(atanh(cm))))
  fit=list(stfit=doppelgangR:::st.mle(y=as.vector(atanh(cm))))
  dp=fit$stfit$dp;if(i==112)print(dp)
  # Bounded inversion of the same fitted skew-t for draw 112 (unstable Newton iteration).
  if(i==112)cut=vapply(grid$tail,function(p)uniroot(function(q)integrate(function(z)if(dp['df']>10000)2*dnorm(z)*pnorm(dp['shape']*z) else doppelgangR:::dst(z,shape=dp['shape'],df=dp['df']),q,Inf,rel.tol=1e-9)$value-p,c(-1,12),tol=1e-9)$root*dp['scale']+dp['location'],numeric(1)) else cut=vapply(grid$tail,function(p)doppelgangR:::qst(1-p,location=dp['location'],scale=dp['scale'],shape=dp['shape'],df=dp['df']),numeric(1))
  stopifnot(all(is.finite(cut)),all(diff(cut)<=0))
  hits=outer(as.vector(atanh(cm)),cut,'>')
  dimnames(cm)=ids
  pairs=outer(ids[[1]],ids[[2]],paste,sep='~')
  stopifnot(setequal(pairs[hits[,5]],old[[j]]$pairs))
  if(i<0)for(k in 1:7){
   a=doppelgangR::outlierFinder(cm,bonf.prob=grid$bonf[k],transFun=atanh,tail='upper')$outlierFinder.res
   stopifnot(setequal(with(subset(a,doppel),if(nrow(subset(a,doppel)))paste(sample1,sample2,sep='~')else character()),pairs[hits[,k]]))
  }
  list(count=colSums(hits),dp=dp,cut=cut,cm=if(i<0)cm)
 })
 saveRDS(ans,paste0(cache,i,'.rds'))
}
if(sys.nframe()==0){
 if(!length(args)){scan1(-2);scan1(-3)} else for(i in seq(as.integer(args[1]),500,as.integer(args[2])))scan1(i)
}
