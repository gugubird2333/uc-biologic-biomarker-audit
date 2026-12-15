source("outputs/Phase1B/scripts/common.R")
details=NULL;tests=NULL
for(k in panel){
 z=do.call(rbind,lapply(0:100,function(i)rd(paste0(k,"_perm",i))))
 stopifnot(nrow(z)==303,all(is.finite(z$auc)))
 details=rbind(details,z)
 v=tapply(z$auc,z$iteration,mean)
 real=v["0"];null=v[names(v)!="0"]
 tests=rbind(tests,data.frame(lineage=k,alpha=rd(paste0(k,"_main"))$alpha,observed=real,p_package=mean(null>real),p_plus1=(1+sum(null>=real))/101,flags=sum(z$flag!=0),null_median=median(null)))
}
tests$BH=p.adjust(tests$p_plus1,"BH")
wt(details,"permutation_folds");wt(tests,"permutation");print(tests)

