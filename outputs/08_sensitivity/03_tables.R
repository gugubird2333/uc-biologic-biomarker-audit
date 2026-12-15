o='outputs/08_sensitivity/'
t=read.csv(paste0(o,'longitudinal.csv'))
z=lapply(1:500,function(i)readRDS(paste0('work/bench9/',i,'.rds')))
old=read.csv('outputs/08_overlap/draws.csv')
all=list()
for(j in 1:2){
 d=t(sapply(z,function(x)x[[j]]$count))
 stopifnot(all(old[[j+2]]==d[,5]),all(apply(d,1,function(x)all(diff(x)>=0))))
 colnames(d)=t$label[1:12]
 all[[j]]=data.frame(model=paste0('B',j),draw=1:500,d)
 for(k in 1:12){
  i=k+(j-1)*12;x=d[,k]
  t[i,c('mean','p025','median','p975','maximum','nonzero','increase','increase_any_pp','ge_target')]=as.list(c(mean(x),quantile(x,c(.025,.5,.975)),max(x),sum(x>0),mean(x-d[,5]),100*mean((x>0)-(d[,5]>0)),sum(x>=t$pre[i])))
 }
}
n=do.call(rbind,all)
write.csv(n,paste0(o,'reference_draws.csv'),row.names=F)
write.csv(t,paste0(o,'sensitivity.csv'),row.names=F)
q=t[,c('model','label','bonf','tail','pre','post','DG_obs','pre_in21','pre_in17','both_in17','mean','median','nonzero','increase','increase_any_pp','remaining_obs','remaining_expected','remaining_Holm','DG_Holm')]
notes=c('B1 = ComBat on. B2 = off. 24 x 23 edges, Pearson + Fisher z + skew-t upper tail.',
'bonf: doppelgangR bonf.prob. Blank: exploratory unadjusted tail, NOT a package default.',
'tail: fitted upper-tail area per pair. These are not observed false-positive rates.',
'pre / post: numbers of edges flagged at each visit. DG_obs: same flagged edges at both visits.',
'pre_in21 / pre_in17: overlaps with baseline MNN / stable MNN. both_in17 requires both visits.',
'mean to maximum: control counts over 500 matched draws. nonzero: draws with any candidate.',
'increase: paired mean change vs default. increase_any_pp: percentage-point change vs default.',
'ge_target: number of draws with at least the target count, descriptive only.',
'remaining: baseline MNN edges not flagged at baseline, checked against follow-up MNN.',
'DG: intersection of baseline and follow-up flags, NOT restricted to MNN.',
'100000 response x Y-stratified relinkings. Holm over 24 settings per endpoint, exploratory.',
'pairs: 0 neither visit, 1 baseline only, 2 follow-up only, 3 both. Only baseline MNN edges.',
'More than 23 edges possible. Pair counts are not unique persons or identity confirmations.')
writexl::write_xlsx(list(Guide=data.frame(notes),Summary=q,Details=t,Draws=n,Pairs=read.csv(paste0(o,'pairs21.csv'))),paste0(o,'Table_S8_sensitivity.xlsx'))
print(q[q$label%in%c('default','b75','b100','t010','t025','t050','t100'),c('model','label','mean','median','nonzero','increase','remaining_Holm','DG_Holm')],row.names=F)
