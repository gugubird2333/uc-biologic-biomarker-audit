o='outputs/08_overlap/'
w=function(x,f)write.csv(x,paste0(o,f,'.csv'),row.names=FALSE,na='NA')
list2env(readRDS('work/bench8/data.rds'),.GlobalEnv)
getres=function(i)readRDS(paste0('work/bench8/res',i,'.rds'))
rr=lapply(1:500,getres)
stopifnot(all(vapply(rr,function(z)all(vapply(z[1:2],function(p)!anyNA(p$pairs)&&!length(p$warnings),logical(1))),logical(1))))
N=read.csv('outputs/Overlap/negative_draws.csv')
stopifnot(isTRUE(all.equal(do.call(rbind,lapply(rr,'[[','check')),N,tolerance=1e-12,check.attributes=FALSE)))
ledger=read.csv('outputs/Final_Audit/bulk_ID_ledger.csv')
gsm=function(i,t='include')with(ledger,GSM[cohort==paste0('GSE',i)&selection==t])
stopifnot(!length(intersect(gsm(92415),gsm(206285))),!length(intersect(gsm(16879),gsm(73661))),!length(intersect(gsm(16879,'post'),gsm(73661,'post'))),!length(intersect(gsm(12251),gsm(23597))),length(intersect(gsm(14580),gsm(16879)))==24)
Z=list(readRDS('work/bench8/revG.rds'),getres(-1),getres(-2),getres(-3))
for(i in 2:5)for(cb in c(TRUE,FALSE)){
 h=readRDS(paste0('work/bench8/full',i,cb,'.rds'))[['left:right']]$expr.doppels$outlierFinder.res
 hit=subset(h,doppel)
 j=if(i==5)1 else i
 z=m[[j]];if(i==5)z[[2]]=z[[2]][,24:1]
 expected=Z[[j]][[if(cb)1 else 2]]$pairs
 stopifnot(nrow(hit)==length(expected))
 if(nrow(hit))stopifnot(setequal(expected,paste(colnames(z[[1]])[as.integer(sub('left:L','',hit$sample1))],colnames(z[[2]])[as.integer(sub('right:R','',hit$sample2))],sep='~')))
}
# Construct reference keys independently of expression or MNN calls.
fetch=function(i)subset(ledger,cohort==paste0('GSE',i)&selection=='include')
u=merge(fetch(14580),fetch(16879),by='GSM')
act=function(i){z=fetch(i);unique(data.frame(id=z$raw_id,dose=sub('/W0.*','',z$raw_title)))}
v=merge(act(12251),act(23597),by=c('id','dose'))
P=list(paste(u$raw_id.x,u$raw_id.y,sep='~'),paste(v$id,v$id,sep='~'))
stopifnot(length(unique(P[[1]]))==24,length(unique(P[[2]]))==22)
keys=c('A','B1','B2','C')
calls=lapply(1:4,function(i)c(list(A=if(i==1)P[[1]] else character()),lapply(Z[[i]][1:3],'[[','pairs')))
S=do.call(rbind,lapply(1:2,function(i)do.call(rbind,lapply(keys,function(k){
 s=calls[[i]][[k]];a=length(intersect(s,P[[i]]));n=length(s);p=length(P[[i]])
 data.frame(ref=names(m)[i],method=k,expected=p,calls=n,TP=a,FP=n-a,FN=p-a,precision=if(n)a/n else NA,recall=a/p,F1=2*a/(n+p),ambiguous=if(n)sum(sapply(1:2,function(j)sum(table(sapply(strsplit(s,'~'), '[',j))>1)))else 0)
}))))
w(S,'S8A_positive')
D=data.frame(draw=1:500,A=0,B1=sapply(rr,function(x)length(x$B1$pairs)),B2=sapply(rr,function(x)length(x$B2$pairs)),C=sapply(rr,function(x)length(x$C$pairs)))
w(D,'draws')
w(data.frame(draw=1:500,left=sapply(ix,function(x)paste(x[[1]],collapse=';')),right=sapply(ix,function(x)paste(x[[2]],collapse=';'))),'indices')
H=do.call(rbind,lapply(keys,function(k){x=D[[k]];data.frame(method=k,draws=500,mean=mean(x),median=median(x),Q1=quantile(x,.25),Q3=quantile(x,.75),low=quantile(x,.025),high=quantile(x,.975),max=max(x),nonzero=sum(x>0),median_per23=median(x)/23)}))
w(H,'S8B_negative')
T=do.call(rbind,lapply(keys,function(k){
 a=calls[[3]][[k]];b=calls[[4]][[k]];n=length(a);s=length(intersect(a,b))
 data.frame(method=k,baseline=n,baseline_per23=n/23,followup=length(b),shared_C=length(intersect(a,calls[[3]]$C)),stable=s,conditional=if(n)s/n else NA)
}))
w(T,'S8C_target')
t=read.csv('outputs/Overlap/target.csv')
k=paste(t$id1,t$id2,sep='~')
stopifnot(setequal(k[t$mnn],calls[[3]]$C),setequal(k[t$stable],intersect(calls[[3]]$C,calls[[4]]$C)),T$followup[4]==19)
w(data.frame(t[t$mnn,c('gsm1','gsm2','r','gap','stable')],B1=k[t$mnn]%in%calls[[3]]$B1,B2=k[t$mnn]%in%calls[[3]]$B2),'target_pairs')
w(data.frame(method='D',base=21,stable=17,stable_per23=17/23,retained=17/21),'S8D_longitudinal')
print(S);print(H);print(T)
