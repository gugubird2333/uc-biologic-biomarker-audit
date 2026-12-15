library(matrixStats)
source("outputs/scripts/02_bulk.R")
source("outputs/Overlap/common.R")
path="outputs/IG_pair_v3/"
genes=c("IGFBP5","C11orf96")
savecsv=function(x,n)write.csv(x,paste0(path,n,".csv"),row.names=FALSE,na="")
a=subset(b,gse=="GSE16879");v=subset(b,gse=="GSE73661")
x=readRDS("work/processed/GSE16879.rds");y=readRDS("work/processed/GSE73661.rds")
u=proc("GSE16879",TRUE);w2=proc("GSE73661",TRUE)
stopifnot(identical(colnames(x),a$patient),identical(colnames(y),v$patient))
auto=read.csv("outputs/Overlap/autosomes.csv")
old=read.csv("outputs/Overlap/target.csv")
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
annot=function(p){
 an=fread(paste0("work/raw/",p,".annot.gz"),skip="ID\tGene title",quote="",sep="\t",select=c(1,3,4),colClasses="character",fill=T)
 setnames(an,c("id","gene","ent"));an[grepl("^[[:alnum:]][[:alnum:]._-]*$",gene)&!grepl("///",ent,fixed=T)&!startsWith(id,"AFFX")]
}
an=annot("GPL570");aa=annot("GPL6244")
savecsv(rbind(data.frame(platform="GPL570",an[gene%in%genes]),data.frame(platform="GPL6244",aa[gene%in%genes])),"probes")
f="work/overlap/ref12251.gz";con=gzfile(f);z=readLines(con,100);close(con)
get1=function(k)gsub('"','',strsplit(grep(paste0("^!Sample_",k,"\t"),z,value=T),"\t")[[1]][-1])
tit=get1("title");use=grepl("/W0",tit);ids=get1("geo_accession")[use]
pid=sub("/.*","",tit[use]);lab=get1("characteristics_ch1")[use];print(table(lab))
stopifnot(all(lab%in%c("WK8RSPHM: Yes","WK8RSPHM: No")))
resp=ifelse(lab=="WK8RSPHM: Yes","R","NR")
stopifnot(all(sapply(split(resp,pid),function(v)length(unique(v))==1)))
raw=fread(f,skip=which(z=="!series_matrix_table_begin"),sep="\t",select=c("ID_REF",ids),colClasses=list(character="ID_REF"),fill=T)
raw=raw[-nrow(raw),];ok=raw$ID_REF%in%an$id
m=log2(as.matrix(raw[,..ids])+1)
t1=data.table(gene=an$gene[match(raw$ID_REF[ok],an$id)],m[ok,,drop=F])[,lapply(.SD,median),by=gene]
mat=as.matrix(t1[,-1]);rownames(mat)=t1$gene
stopifnot(identical(colnames(mat),ids),all(is.finite(mat)))
tag=function(id)ifelse(is.na(id),"unmatched",ifelse(key$longitudinal[id],"longitudinal","baseline_only"))
meta=data.frame(cohort=c(rep("GSE12251",length(ids)),a$gse,v$gse),gsm=c(ids,a$gsm,v$gsm),pid=c(pid,a$patient,v$patient),group=c(resp,a$response,v$response),match=c(rep("not_screened",length(ids)),tag(match(a$gsm,key$GSM16879)),tag(match(v$gsm,key$GSM73661))))
G=intersect(rownames(mat),rownames(x))
X=cbind(mat[G,],x[G,]);colnames(X)=c(ids,a$gsm)
savecsv(cbind(meta,t(cbind(X[genes,],y[genes,]))),"samples")
saveRDS(X,"work/ig2/discovery.rds")

audit=read.csv("outputs/audit/GSE73661_all.csv",colClasses="character",check.names=FALSE)
post=audit[match(v$followup_GSM,audit$gsm),]
stopifnot(all(post$patient==v$patient),all(post$reason=="post"),all(ifelse(as.numeric(post[["mayo endoscopic subscore"]])<=1,"R","NR")==v$response))
print(table(post$response,sub(".*UC (NR|R) W.*","\\1",post$title)))
savecsv(data.frame(gsm=v$gsm,followup=post$gsm,title=post$title,MES=post[["mayo endoscopic subscore"]],group=v$response,t(w2[genes,])),"visit")


g=setdiff(auto$gene,genes)
h=pairsM(u,w2);j=match(h$id2,v$patient)
savecsv(subset(data.frame(baseline16879=a$gsm,baseline73661=v$gsm[j],post73661=v$followup_GSM[j],mutual=h$mnn,correlation=h$r),mutual),"post_pairs")
common=intersect(rownames(x),rownames(y))
saveRDS(list(x=x[common,],y=y[common,],u=u[common,],w2=w2[common,],a=a,v=v,auto=auto,old=old),paste0(path,"match_inputs.rds"))
saveRDS(X,paste0(path,"discovery.rds"))


