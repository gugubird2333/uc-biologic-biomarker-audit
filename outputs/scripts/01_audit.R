options(stringsAsFactors=FALSE)
dir.create("work/processed",showWarnings=FALSE)
emit=function(x,f) write.csv(x,file.path("outputs/audit",paste0(f,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
meta=function(g){
 f=paste0("work/raw/",g,"_series_matrix.txt.gz")
 if(!file.exists(f)||file.size(f)<100000) f=paste0("work/",g,".head")
 con=gzfile(f);a=readLines(con,135,warn=FALSE);close(con)
 stopifnot(any(a=="!series_matrix_table_begin"))
 getrow=function(k)gsub('"',"",strsplit(grep(paste0("^!Sample_",k,"\t"),a,value=T),"\t")[[1]][-1],fixed=T)
 m=data.frame(gse=g,gsm=getrow("geo_accession"),title=getrow("title"),platform=getrow("platform_id"))
 for(l in grep("^!Sample_characteristics_ch1\t",a,value=T)){
 v=gsub('"',"",strsplit(l,"\t")[[1]][-1],fixed=T)
 m[[sub(": .*","",v[1])]]=sub("^[^:]*: ","",v)
 }
 m
}
u=meta("GSE23597");v=meta("GSE16879");w=meta("GSE73661")
u$patient=u$subject
u$reason=with(u,ifelse(time!="W0","post",ifelse(!dose%in%c("5mg/kg","10mg/kg"),"not_IFX","include")))
u$endpoint="W8_response"
u$response=ifelse(u[["wk8 response"]]=="Yes","R",ifelse(u[["wk8 response"]]=="No","NR",NA))
v$patient=sub("_.*","",v$title)
v$reason=ifelse(v$disease!="UC","not_UC",ifelse(v[["before or after first infliximab treatment"]]!="Before first infliximab treatment","post","include"))
v$endpoint="W4-6_endoscopy_histology"
v$response=ifelse(v[["response to infliximab"]]=="Yes","R",ifelse(v[["response to infliximab"]]=="No","NR",NA))
w$patient=w[["study individual number"]]
ifx=w[["induction therapy_maintenance therapy"]]=="IFX"
wk=w[["week (w)"]]
w$reason=ifelse(!ifx,"not_IFX",ifelse(wk=="W0","include","post"))
post=w[ifx & wk=="W4_W6",]
stopifnot(!anyDuplicated(post$patient))
ix=match(w$patient,post$patient); ix[!ifx]=NA
w$followup_GSM=post$gsm[ix]
w$followup_Mayo=as.integer(post[["mayo endoscopic subscore"]][ix])
w$endpoint="W4-6_Mayo_0_or_1"
w$response=ifelse(w$followup_Mayo%in%0:1,"R",ifelse(w$followup_Mayo%in%2:3,"NR",NA))
print(post$title);print(w[w$reason=="include",c("patient","followup_Mayo","response")])
stopifnot(all(grepl("_UC R ",post$title)==(as.integer(post[["mayo endoscopic subscore"]])<2)))
assemble=function(m){
 g=m$gse[1]
 emit(m,paste0(g,"_all"))
 b=subset(m,reason=="include")
 stopifnot(!anyNA(b$response),!anyDuplicated(b$gsm))
 do.call(rbind,lapply(unique(b$patient),function(p){
  z=b[b$patient==p,];stopifnot(length(unique(z$response))==1)
  data.frame(gse=g,patient=p,platform=z$platform[1],gsm=paste(z$gsm,collapse="|"),arrays=nrow(z),endpoint=z$endpoint[1],response=z$response[1],NR=as.integer(z$response[1]=="NR"),dose=if(g=="GSE23597")z$dose[1] else NA,followup_GSM=if(g=="GSE73661")z$followup_GSM[1] else NA)
 }))
}
b=do.call(rbind,lapply(list(u,v,w),assemble))
print(table(b$gse,b$response)); stopifnot(!anyDuplicated(unlist(strsplit(b$gsm,"|",fixed=T))))
emit(b,"baseline_patients")
a=read.csv(gzfile("work/raw/GSE214695_cell_annotation.csv.gz"),encoding="UTF-8")
a=a[grepl("^UC[1-6]$",a$sample),]
stopifnot(!anyDuplicated(paste(a$sample,a$cell_id)))
tt=unclass(table(a$annotation,a$sample))
z=data.frame(annotation=rownames(tt),tt,total=rowSums(tt),donors=rowSums(tt>0))
emit(z[order(-z$total),],"UC_annotations");print(colSums(tt));print(sum(tt));print(z[grep("Inflammatory|M1 |IDA ",z$annotation),])
saveRDS(a,"work/processed/annotation.rds")
saveRDS(b,"work/processed/baseline.rds")

