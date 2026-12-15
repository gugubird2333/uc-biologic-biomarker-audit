source('outputs/08_sensitivity/01_grid.R')
write=function(d,n)write.csv(d,paste0(out,n,'.csv'),row.names=FALSE)
getfit=function(i)readRDS(paste0(cache,i,'.rds'))
core=readRDS('work/overlap/core.rds')
e=subset(core$b,gse=='GSE73661')
ys=colMeans(t(scale(t(core$y[c('RPS4Y1','DDX3Y','KDM5D'),]))))
strata=interaction(e$response,ys>0,drop=TRUE)
stopifnot(identical(e$patient,colnames(core$y)))
B=100000L
set.seed(20261218)
perm=matrix(seq_len(23),23,B)
for(v in split(seq_len(23),strata))perm[v,]=replicate(B,v[sample.int(length(v))])
edges=function(d){
 a=matrix(FALSE,24,23,dimnames=list(colnames(core$x),colnames(core$y)))
 a[cbind(match(d$id1[d$mnn],rownames(a)),match(d$id2[d$mnn],colnames(a)))]=TRUE
 a
}
base=edges(core$d);post=edges(core$h)
stopifnot(sum(base&post)==17)
# For each right-side follow-up column, permute its link to baseline within strata.
null=function(a,b){
 z=crossprod(a*1,b*1)
 s=integer(B)
 for(j in 1:23)s=s+z[perm[j,],j]
 obs=sum(a&b)
 c(obs=obs,expected=mean(s),q95=unname(quantile(s,.95)),max=max(s),exceed=sum(s>=obs),p=(sum(s>=obs)+1)/(B+1))
}
tab=list()
details=which(base,arr.ind=TRUE)
detail=data.frame(left=core$b$gsm[core$b$gse=='GSE16879'][details[,1]],right=e$gsm[details[,2]],stable=post[details])
for(j in 1:2){
 a=getfit(-2)[[j]];b=getfit(-3)[[j]]
 stopifnot(identical(dimnames(a$cm),dimnames(base)),identical(dimnames(b$cm),dimnames(base)))
 for(k in seq_len(nrow(grid))){
 u=atanh(a$cm)>a$cut[k];v=atanh(b$cm)>b$cut[k]
 # residual evidence uses baseline calls only, never selects by follow-up status
 res=null(base&!u,post);dg=null(u,v)
 tab[[length(tab)+1]]=data.frame(model=paste0('B',j),grid[k,],r_pre=tanh(a$cut[k]),r_post=tanh(b$cut[k]),pre=sum(u),post=sum(v),pre_in21=sum(u&base),pre_in17=sum(u&base&post),both_in17=sum(u&v&base&post),remaining_pre=sum(base&!u),as.data.frame(as.list(setNames(res,paste0('remaining_',names(res))))),as.data.frame(as.list(setNames(dg,paste0('DG_',names(dg))))))
 detail[[paste0('B',j,'_',grid$label[k])]]=u[details]+2*v[details]
 }
}
T=do.call(rbind,tab)
T$remaining_Holm=p.adjust(T$remaining_p,'holm')
T$DG_Holm=p.adjust(T$DG_p,'holm')
write(T,'longitudinal');write(detail,'pairs21')
print(T[,c('model','label','pre','pre_in17','both_in17','remaining_obs','remaining_expected','remaining_p','DG_obs','DG_p')],row.names=FALSE)
