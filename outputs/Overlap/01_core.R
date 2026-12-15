source("outputs/scripts/02_bulk.R")
library(matrixStats)
source("outputs/Overlap/common.R")
p=c("work/raw/GPL570.annot.gz","work/raw/GPL6244.annot.gz","work/b/GPL13158.gz")
chrom=function(f){
 a=fread(f,skip="ID\tGene title",quote="",sep="\t",select=c(1,3,4,15),colClasses="character",fill=T)
 setnames(a,c("id","gene","ent","loc"))
 a=a[grepl("^[[:alnum:]][[:alnum:]._-]*$",gene)&!grepl("///",ent,fixed=T)&!startsWith(id,"AFFX")]
 a[,chr:=sub("^Chromosome ([0-9]+)(,.*|$)","\\1",loc)]
 a[grepl("///",loc,fixed=T)|!chr%in%as.character(1:22),chr:=NA_character_]
 a[,.(chr=if(anyNA(chr)||uniqueN(chr)!=1)NA_character_ else chr[1]),by=gene]
}
maps=lapply(p,chrom)
auto=Reduce(function(a,b)merge(a,b,by=c("gene","chr")),maps)
auto=auto[!is.na(chr)]
loadm=function(i)readRDS(paste0("work/processed/GSE",i,".rds"))
x=loadm(16879);y=loadm(73661);t1=loadm(23597)
l=readRDS("work/b/GSE92415.rds")$m;r=readRDS("work/b/GSE206285.rds")$m
g=sort(Reduce(intersect,list(auto$gene,rownames(x),rownames(y),rownames(t1),rownames(l),rownames(r))))
stopifnot(length(g)>10000,!anyDuplicated(g),!any(c("XIST","RPS4Y1","KDM5D","DDX3Y")%in%g))
w(auto[match(g,gene)],"autosomes")
cat("genes",length(g),"\n")
d=pairsM(x,y);h=pairsM(proc("GSE16879",TRUE),proc("GSE73661",TRUE))
a=b[b$gse=="GSE16879",];e=b[b$gse=="GSE73661",]
post=function(id,tab){
 z=read.csv(paste0("outputs/audit/GSE",id,"_all.csv"),colClasses="character")
 z=z[z$reason=="post",];stopifnot(!anyDuplicated(z$patient))
 z$gsm[match(tab$patient,z$patient)]
}
a$followup_GSM=post(16879,a);stopifnot(all(e$followup_GSM==post(73661,e)))
stopifnot(identical(d$id1,h$id1),identical(a$patient,d$id1),identical(e$patient,colnames(y)),!anyNA(c(a$followup_GSM,e$followup_GSM)))
ys=function(m)colMeans(t(scale(t(m[c("RPS4Y1","DDX3Y","KDM5D"),]))))
j=match(d$id2,e$patient);k=match(h$id2,e$patient)
old=read.csv("outputs/audit/overlap_recheck.csv",colClasses="character",na.strings="")
stopifnot(identical(old$id16879,d$id1))
D=data.frame(d,gsm1=a$gsm,gsm2=e$gsm[j],response1=a$response,response2=e$response[j],Y1=ys(x),Y2=ys(y)[j],
 sameY=ifelse(d$mnn,(ys(x)>0)==(ys(y)[j]>0),NA),prior=old$base,post_id=h$id2,post_gsm1=a$followup_GSM,post_gsm2=e$followup_GSM[k],post_r=h$r,post_gap=h$gap,post_mnn=h$mnn,stable=d$mnn&h$mnn&j==k)
print(statsM(d));print(statsM(h));print(table(D$stable));print(table(D$sameY));w(D,"target")
# Randomize the GSE73661 follow-up linkage within strata. Conditional exact law
# via inclusion-exclusion over disjoint eligible row/column matches.
perm=function(strata,label,B=100000L){
 groups=split(seq_along(strata),strata)
 elig=d$mnn&h$mnn&strata[j]==strata[k]
 nobs=sum(D$stable);pm=1;sim=integer(B)
 for(ix in groups){
  n=length(ix);m=sum(elig&k%in%ix)
  v=sapply(0:m,function(u){q=u:m;sum((-1)^(q-u)*choose(q,u)*choose(m,q)*exp(lgamma(n-q+1)-lgamma(n+1)))})
  tmp=numeric(length(pm)+m);for(ii in seq_along(pm))tmp[ii+0:m]=tmp[ii+0:m]+pm[ii]*v;pm=tmp
  if(m>0){
   # Map follow-up indices to random baseline IDs within this stratum.
   edges=which(elig&k%in%ix)
   draws=matrix(replicate(B,ix[sample.int(n)]),nrow=n)
   sim=sim+colSums(draws[match(k[edges],ix),,drop=FALSE]==j[edges])
  }
 }
 stopifnot(abs(sum(pm)-1)<1e-8,abs(mean(sim)-sum((seq_along(pm)-1)*pm))<.05)
 w(data.frame(count=seq_along(pm)-1,exact=pm,frequency=tabulate(sim+1,nbins=length(pm))),paste0("null_",label))
 data.frame(scheme=label,groups=paste(lengths(groups),collapse="/"),eligible=sum(elig),observed=nobs,B,exceed=sum(sim>=nobs),p_mc=(1+sum(sim>=nobs))/(1+B),p_exact=sum(pm[(nobs+1):length(pm)]),expected=mean(sim),q95=quantile(sim,.95),maximum=max(sim))
}
set.seed(20261214)
P=rbind(perm(e$response,"response"),perm(interaction(e$response,ys(y)>0,drop=T),"response_Y"))
w(P,"permutations");print(P)
saveRDS(list(g=g,x=x,y=y,t1=t1,l=l,r=r,d=d,h=h,b=b), "work/overlap/core.rds")
set.seed(20261215)
N=do.call(rbind,lapply(1:500,function(i)statsM(pairsM(l[,sample.int(ncol(l),24)],r[,sample.int(ncol(r),23)]))))
w(N,"negative_draws");print(summary(N))
