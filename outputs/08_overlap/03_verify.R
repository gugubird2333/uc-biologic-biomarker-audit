source('outputs/08_overlap/02_compare.R',local=TRUE)
revG=m[[1]]
revG[[2]]=revG[[2]][,24:1]
saveRDS(compare(revG[[1]],revG[[2]]),'work/bench8/revG.rds')
for(i in 2:5)for(cb in c(TRUE,FALSE)){
 z=if(i==5)revG else m[[i]]
 for(j in 1:2)colnames(z[[j]])=paste0(c("L","R")[j],seq_len(ncol(z[[j]])))
 es=list(left=ExpressionSet(z[[1]]),right=ExpressionSet(z[[2]]))
 obj=doppelgangR(es,phenoFinder.args=NULL,corFinder.args=list(separator=':',use.ComBat=cb,method='pearson'),cache.dir=NULL,BPPARAM=SerialParam(),verbose=FALSE)
 a=obj@fullresults
 if(i==2&&cb)str(a,max.level=3)
 saveRDS(a,paste0('work/bench8/full',i,cb,'.rds'))
}
