library(data.table)
setDTthreads(3)
b=readRDS("work/processed/baseline.rds")
proc=function(g,followup=FALSE) {
 z=b[b$gse==g,];p=unique(z$platform);stopifnot(length(p)==1)
 if(followup){
  post=read.csv(paste0("outputs/audit/",g,"_all.csv"),colClasses="character")
  post=post[post$reason=="post",];stopifnot(!anyDuplicated(post$patient))
  z$gsm=post$gsm[match(z$patient,post$patient)]
  stopifnot(!anyNA(z$gsm))
 }
 f=paste0("work/raw/",g,"_series_matrix.txt.gz")
 h=gzfile(f); hh=readLines(h,135);close(h)
 first=which(hh=="!series_matrix_table_begin");stopifnot(length(first)==1)
 ids=unlist(strsplit(z$gsm,"|",fixed=T))
 # Follow-up data are isolated and only used for sample-overlap checks.
 x=fread(f,skip=first,sep="\t",select=c("ID_REF",ids),colClasses=list(character="ID_REF"),fill=T,showProgress=F)
 stopifnot(tail(x$ID_REF,1)=="!series_matrix_table_end",!anyDuplicated(x$ID_REF),all(ids%in%names(x)))
 x=x[-nrow(x),]
 m=as.matrix(x[,..ids]);rownames(m)=x$ID_REF
 print(quantile(m));stopifnot(all(is.finite(m)))
 if(p=="GPL570"){stopifnot(quantile(m,.99)>100,min(m)>=0);m=log2(m+1)}else stopifnot(quantile(m,.99)<40)
 q=data.frame(gsm=ids,median=apply(m,2,median),iqr=apply(m,2,IQR),median_corr=apply(cor(m),2,median))
 if(!followup)write.csv(q,paste0("outputs/audit/",g,"_array_qc.csv"),row.names=F)
 if(g=="GSE23597")cat("P13 Pearson",cor(m[,"GSM578740"],m[,"GSM578741"]),"\n")
 # Use deposited normalized expression. Mean across duplicate arrays, then median across probes.
 mat=sapply(strsplit(z$gsm,"|",fixed=T),function(i)rowMeans(m[,i,drop=F]))
 colnames(mat)=z$patient
 f=paste0("work/raw/",p,".annot.gz")
 a=fread(f,skip="ID\tGene title",quote="",sep="\t",select=c(1,3,4),colClasses="character",fill=T,showProgress=F)
 setnames(a,c("probe","gene","entrez"));a=a[match(rownames(mat),probe)]
 clean=!is.na(a$gene)&grepl("^[[:alnum:]][[:alnum:]._-]*$",a$gene)&!grepl("///",a$entrez,fixed=T)&!startsWith(rownames(mat),"AFFX")
 stopifnot(sum(clean)>10000)
 d=data.table(gene=a$gene[clean],mat[clean,,drop=FALSE])
 # One row per symbol, deterministic, response-blind probe aggregation.
 d=d[,lapply(.SD,median),by=gene]
 y=as.matrix(d[,-1]);rownames(y)=d$gene
 stopifnot(identical(colnames(y),z$patient),all(is.finite(y)),!anyDuplicated(rownames(y)))
 if(followup)return(y)
 saveRDS(y,paste0("work/processed/",g,".rds"))
 print(data.frame(gse=g,probes=nrow(m),single_mapping=sum(clean),genes=nrow(y),patients=ncol(y)))
 write.csv(data.frame(gse=g,probes=nrow(m),single_mapping=sum(clean),genes=nrow(y),patients=ncol(y)),paste0("outputs/audit/",g,"_genes.csv"),row.names=F)
}
args=commandArgs(TRUE)
if(sys.nframe()==0)for(g in if(length(args))args else unique(b$gse)) proc(g)

