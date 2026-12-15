root='work/bench8/'
.libPaths(c(paste0(root,'lib'),.libPaths()))
suppressPackageStartupMessages({library(doppelgangR);library(matrixStats)})
register(SerialParam())
stopifnot(packageVersion('doppelgangR')=='1.38.0')
source('outputs/Overlap/common.R')
list2env(readRDS(paste0(root,'data.rds')),.GlobalEnv)
compare=function(u,v){
 key=function(a,b)paste(a,b,sep='~')
 q=pairsM(u,v);C=with(subset(q,mnn),key(id1,id2))
 labels=list(colnames(u),colnames(v))
 colnames(u)=paste0('L',seq_len(ncol(u)));colnames(v)=paste0('R',seq_len(ncol(v)))
 es=list(left=ExpressionSet(u),right=ExpressionSet(v))
 run=function(cb){
  warn=character()
  res=tryCatch(withCallingHandlers({
   cm=doppelgangR::corFinder(es,use.ComBat=cb,method='pearson')
   stopifnot(all(is.finite(cm)))
   hit=doppelgangR::outlierFinder(cm,bonf.prob=.5,transFun=atanh,tail='upper')$outlierFinder.res
   stopifnot(nrow(hit)==length(cm),!anyNA(hit$doppel))
   hit=hit[hit$doppel,]
   a=match(hit$sample1,colnames(u));b=match(hit$sample2,colnames(v))
   stopifnot(!anyNA(c(a,b)))
   if(nrow(hit))key(labels[[1]][a],labels[[2]][b]) else character()
  },warning=function(w){warn<<-unique(c(warn,conditionMessage(w)));invokeRestart('muffleWarning')}),error=function(e){warn<<-c(warn,conditionMessage(e));NA_character_})
  list(pairs=res,warnings=warn)
 }
 list(B1=run(TRUE),B2=run(FALSE),C=list(pairs=C),check=statsM(q))
}
task=function(i){
 z=if(i<=0)m[[1-i]] else list(l[,ix[[i]][[1]]],r[,ix[[i]][[2]]])
 a=compare(z[[1]],z[[2]])
 saveRDS(a,paste0(root,'res',i,'.rds'))
 a
}
args=commandArgs(TRUE)
if(sys.nframe()==0)if(!length(args)){
 for(i in 0:-3){a=task(i);print(lapply(a[1:3],function(x)list(length(x$pairs),head(x$pairs),x$warnings)))}
 writeLines(capture.output(sessionInfo()),'outputs/08_overlap/session.txt')
}else for(i in seq(as.integer(args[1]),500,as.integer(args[2])))task(i)
