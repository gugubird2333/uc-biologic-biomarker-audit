library(matrixStats)
source('common.R')
list2env(readRDS('match_inputs.rds'),.GlobalEnv)
path='./'
genes=c("IGFBP5","C11orf96")
savecsv=function(x,n)write.csv(x,paste0(path,n,".csv"),row.names=FALSE,na="")
ans=list()
for(mode in c("original","minus_IGFBP5","minus_both","minus_chr2_11","all_shared_minus_IGFBP5")){
 g=switch(mode,original=auto$gene,minus_IGFBP5=setdiff(auto$gene,genes[1]),minus_both=setdiff(auto$gene,genes),minus_chr2_11=auto$gene[!auto$chr%in%c(2,11)],all_shared_minus_IGFBP5=setdiff(intersect(rownames(x),rownames(y)),genes[1]))
 d=pairsM(x,y);h=pairsM(u,w2)
 d$stable=d$mnn & h$mnn & d$id2==h$id2
 if(mode=="original")stopifnot(all(old$mnn==d$mnn),all(old$stable==d$stable))
 j=match(d$id2,v$patient)
 ans[[mode]]=data.frame(mode,genes=length(g),GSM16879=a$gsm,GSM73661=v$gsm[j],mutual=d$mnn,longitudinal=d$stable,r=d$r,gap=d$gap,original_pair=d$mnn&old$mnn&old$gsm2==v$gsm[j],R16879=a$response,R73661=v$response[j])
}
savecsv(do.call(rbind,ans),"fingerprints")
savecsv(do.call(rbind,lapply(ans,function(d)data.frame(mode=d$mode[1],genes=d$genes[1],mutual=sum(d$mutual),retained=sum(d$original_pair),stable=sum(d$longitudinal)))),"robustness")
key=subset(ans$minus_both,mutual)
stopifnot(sum(key$longitudinal)==17,nrow(key)==21)
g=setdiff(auto$gene,genes)
h=pairsM(u,w2);j=match(h$id2,v$patient)
savecsv(subset(data.frame(baseline16879=a$gsm,baseline73661=v$gsm[j],post73661=v$followup_GSM[j],mutual=h$mnn,correlation=h$r),mutual),"post_pairs")
# Evaluate held-out expression only AFTER selecting reciprocal pairs.
pairsets=lapply(ans,function(t)subset(t,mutual))
stopifnot(identical(pairsets$minus_IGFBP5[,c(3,4,6)],pairsets$minus_both[,c(3,4,6)]) || identical(unname(as.matrix(pairsets$minus_IGFBP5[,c(3,4,6)])),unname(as.matrix(pairsets$minus_both[,c(3,4,6)]))))
s=read.csv("samples.csv")
rhos=lapply(pairsets,function(z){
 i=match(z$GSM16879,a$gsm); j=match(z$GSM73661,v$gsm)
 z$x=x["IGFBP5",i];z$y=y["IGFBP5",j]
 stopifnot(!anyDuplicated(j),all(z$R16879==z$R73661),isTRUE(all.equal(as.numeric(z$x),s$IGFBP5[match(z$GSM16879,s$gsm)])))
 if(z$mode[1]=="minus_IGFBP5")savecsv(z,"heldout_pairs")
 do.call(rbind,lapply(c("all","NR","R"),function(k){
 b=if(k=="all")z else z[z$R73661==k,]
 data.frame(mode=z$mode[1],n_genes=z$genes[1],stratum=k,n=nrow(b),retained=sum(b$original_pair),longitudinal=sum(b$longitudinal),rho=cor(b$x,b$y,method="spearman"))
 }))
})
savecsv(do.call(rbind,rhos),"heldout_correlation")
for(co in c("GSE16879","GSE73661")){
 d=subset(s,cohort==co)
 id=if(co=="GSE16879")key$GSM16879 else key$GSM73661
 stopifnot(all(d$match==ifelse(d$gsm%in%id[key$longitudinal],"longitudinal",ifelse(d$gsm%in%id,"baseline_only","unmatched"))))
}

