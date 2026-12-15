source("outputs/Phase1B/scripts/common.R")
library(data.table);setDTthreads(3)
annots=fread("work/b/GPL13158.gz",skip="ID\tGene title",quote="",sep="\t",select=c(1,3,4),colClasses="character",fill=T)
setnames(annots,c("probe","gene","entrez"))
stopifnot(!anyDuplicated(annots$probe))
annots=annots[!is.na(gene)&grepl("^[[:alnum:]][[:alnum:]._-]*$",gene)&!grepl("///",entrez,fixed=T)&!startsWith(probe,"AFFX")]
sv(annots,"probes")
for(g in commandArgs(TRUE)){
 f=paste0("work/b/",g,".gz");con=gzfile(f);a=readLines(con,120);close(con)
 start=which(a=="!series_matrix_table_begin")
 getv=function(k)gsub('"',"",strsplit(grep(paste0("^!Sample_",k,"\t"),a,value=T),"\t")[[1]][-1],fixed=T)
 h=getv("geo_accession")
 cdat=strsplit(grep("^!Sample_characteristics_ch1\t",a,value=T),"\t")
 val=function(key)vapply(seq_along(h),function(i){
  x=gsub('"',"",vapply(cdat,function(u)u[i+1],""),fixed=T);x=x[startsWith(x,paste0(key,": "))]
  if(length(x)==0)return(NA_character_);stopifnot(length(x)==1);sub("^[^:]*: ","",x)
 },"")
 glm1=g=="GSE92415"
 z=data.frame(gsm=h,id=val(if(glm1)"subject" else "donor id"),arm=val("treatment"),visit=val("visit"),disease=val(if(glm1)"disease" else "diagnosis"))
 if(glm1){
 z$y=match(val("wk6response"),c("Yes","No"))-1;z$mayo=suppressWarnings(as.numeric(val("mayo score")))
 z$include=z$disease%in%"Ulcerative Colitis (UC)" & z$visit%in%"Week 0" & z$arm%in%c("golimumab","Placebo")
 }else{
 z$y=match(val("clinical remission at week 8"),c("Y","N"))-1
 z$mh=match(val("mucosal healing at week 8"),c("Y","N"))-1
 z$include=z$disease%in%"ulcerative colitis"& z$visit%in%"WEEK I-0"
 }
 z$active=as.integer(!grepl("Placebo",z$arm));wt(z,paste0(g,"_audit"))
 d=z[z$include,];print(table(d$arm,d$y))
 stopifnot(!anyDuplicated(d$id),!anyNA(d$id),!anyNA(d$y),nrow(d)==if(glm1)87 else 550,all(getv("platform_id")=="GPL13158"))
 prev=read.csv(paste0("outputs/audit/",g,"_baseline_preview.csv"))
 stopifnot(identical(d$id,prev$id),identical(d$gsm,prev$gsm),identical(d$arm,prev$arm))
 x=fread(f,skip=start,sep="\t",select=c("ID_REF",d$gsm),fill=TRUE,showProgress=FALSE)
 stopifnot(tail(x$ID_REF,1)=="!series_matrix_table_end",!anyDuplicated(x$ID_REF))
 ix=match(x$ID_REF,annots$probe);sel=which(!is.na(ix));ids=d$gsm
 a1=as.matrix(x[sel,..ids]);stopifnot(all(is.finite(a1)),max(a1)<50)
 cat("probes",nrow(x)-1,"unique mappings",length(sel),"\n")
 genes=annots$gene[ix[sel]]
 ii=split(seq_along(genes),genes)
 m=t(vapply(ii,function(i)if(length(i)==1)a1[i,] else matrixStats::colMedians(a1[i,,drop=F]),numeric(nrow(d))))
 colnames(m)=d$gsm;stopifnot(nrow(m)>14000)
 print(dim(m));cc=cor(m);diag(cc)=0;d$maximum_r=apply(cc,2,max);d$closest=d$gsm[max.col(cc,ties.method="first")]
 d$median=matrixStats::colMedians(m);print(range(d$maximum_r))
 wt(d,paste0(g,"_patients"));sv(list(m=m,d=d),g)
}

