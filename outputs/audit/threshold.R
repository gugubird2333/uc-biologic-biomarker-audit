# From project root. No changes to existing results.
.libPaths(c("work/ig2/lib",.libPaths()))
library(limma);library(matrixStats);library(BiocParallel);library(data.table)
if(file.exists("work/ig2/sva/R/ComBat.R")){source("work/ig2/sva/R/helper.R");source("work/ig2/sva/R/ComBat.R")}else ComBat=sva::ComBat
sourceDir="work/fa/outputs/IG_pair_v3/"
if(!file.exists(paste0(sourceDir,"samples.csv")))sourceDir="outputs/IG_pair_v3/"
read=function(f)read.csv(paste0(sourceDir,f,".csv"))
s=subset(read("samples"),cohort!="GSE73661")
p=subset(read("probes"),platform=="GPL570")
f=function(path,ids){
 con=gzfile(path);i=which(readLines(con,135)=="!series_matrix_table_begin");close(con)
 z=fread(path,skip=i,sep="\t",select=c("ID_REF",ids),colClasses=list(character="ID_REF"),fill=T)
 stopifnot(tail(z$ID_REF,1)=="!series_matrix_table_end")
 m=as.matrix(z[-nrow(z),..ids]);rownames(m)=head(z$ID_REF,-1)
 log2(m+1)
}
X=cbind(f("work/overlap/ref12251.gz",s$gsm[1:23]),f("work/raw/GSE16879_series_matrix.txt.gz",s$gsm[24:47]))
Y=readRDS(paste0(sourceDir,"discovery.rds"))
stopifnot(identical(colnames(X),s$gsm),identical(colnames(Y),s$gsm))
for(g in unique(p$gene))stopifnot(max(abs(Y[g,]-colMedians(X[p$id[p$gene==g],])))<1e-10)
pout=list();tout=list()
for(drop in c(0,17,21)){
 use=s$cohort=="GSE12251"|if(drop==0)rep(TRUE,nrow(s)) else if(drop==17)s$match!="longitudinal" else s$match=="unmatched"
 meta=s[use,];k=paste(meta$cohort,meta$pid);d=meta[!duplicated(k),]
 group=as.numeric(d$group=="NR");batch=factor(d$cohort)
 for(scale in c("gene_median","gene_quantile","probe","probe_quantile","gene_mean")){
 m=if(grepl("^probe",scale))X else Y
 if(scale=="gene_mean"){
 an=fread("work/raw/GPL570.annot.gz",skip="ID\tGene title",quote="",sep="\t",select=c(1,3,4),colClasses="character",fill=TRUE)
 setnames(an,c("probe","gene","ent"));an=an[match(rownames(X),probe)]
 ok=an$gene%in%rownames(Y)&!grepl("///",an$ent,fixed=T)&!startsWith(rownames(X),"AFFX")
 sm=rowsum(X[ok,],an$gene[ok]);m=(sm/as.numeric(table(an$gene[ok])[rownames(sm)]))[rownames(Y),]
 }
 m=m[,use];m=sapply(unique(k),function(id)rowMeans(m[,k==id,drop=FALSE]))
 if(grepl("quantile",scale))m=normalizeBetweenArrays(m,method="quantile")
 probe=grepl("^probe",scale)
 if(probe)m=m[!startsWith(rownames(m),"AFFX") & rowSds(m)>0,]
 ids=if(probe)p$id else unique(p$gene)
 for(method in c("fixed","protected")){
 des=if(method=="fixed")model.matrix(~group+batch) else model.matrix(~group)
 N=if(method=="fixed")m else ComBat(m,batch,mod=des,BPPARAM=SerialParam())
 fit=lmFit(N,des)
 a=topTable(eBayes(fit),coef="group",sort.by="none",number=Inf,confint=T,adjust.method="BH")
 tt=treat(fit,lfc=1);tp=tt$p.value[,"group"];tq=p.adjust(tp,"BH")
 i=match(ids,rownames(a));stopifnot(!anyNA(i))
 pout[[length(pout)+1]]=data.frame(drop,scale,method,n=nrow(d),tested=nrow(a),gene=if(probe)p$gene else ids,feature=ids,a[i,c("logFC","CI.L","CI.R","P.Value","adj.P.Val")],joint=abs(a$logFC[i])>=1&a$adj.P.Val[i]<.05,treatP=tp[i],treatQ=tq[i])
 if(scale=="gene_median"){
  b=read("limma");h=b[b$unit=="patient"&b$method==ifelse(method=="fixed","batch_fixed","ComBat_protected")&b$drop==drop,]
  stopifnot(max(abs(a$logFC[i]-h$logFC))<1e-10,max(abs(a$adj.P.Val[i]-h$adj.P.Val))<1e-10)
 }
 }
}
}
write.csv(do.call(rbind,pout),"work/fa/threshold.csv",row.names=FALSE)


