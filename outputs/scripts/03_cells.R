options(Seurat.object.assay.version="v3")
suppressPackageStartupMessages({library(Matrix);library(data.table);library(Seurat)})
setDTthreads(3)
anno=readRDS("work/processed/annotation.rds")
fl=read.delim("work/filelist.txt",check.names=F,comment.char="",quote="")
load_one=function(i){
 s=paste0("UC",i);meta=anno[anno$sample==s,]
 fs=fl[grepl(paste0("^GSM",6614353L+i,"_UC-",i,"_"),fl$Name),]
 path=file.path("work/uc",fs$Name)
 stopifnot(nrow(fs)==3,all(file.size(path)==fs$Size))
 f=function(k)path[grepl(k,path,fixed=T)]
 genes=fread(f("features"),header=F)
 con=gzfile(f("matrix"));dims=scan(text=readLines(con,3)[3],quiet=T);close(con)
 stopifnot(nrow(genes)==dims[1])
 # The files contain the full 10x whitelist. Stream barcodes, avoid a multi-million-name Seurat object.
 con=gzfile(f("barcodes"),"rt")
 index=rep(NA_integer_,nrow(meta)); offset=0L
 repeat{
   block=readLines(con,n=100000L); if(!length(block)) break
   idx=match(meta$cell_id,block)
   ok=!is.na(idx);stopifnot(!any(!is.na(index)&ok))
   index[ok]=idx[ok]+offset;offset=offset+length(block)
 }
 close(con);stopifnot(offset==dims[2],!anyNA(index),!anyDuplicated(index))
 dat=fread(f("matrix"),skip=3,header=F,showProgress=F)
 stopifnot(nrow(dat)==dims[3],all(dat$V3>0))
 sel=match(dat$V2,index);ok=!is.na(sel)
 x=sparseMatrix(i=dat$V1[ok],j=sel[ok],x=dat$V3[ok],dims=c(nrow(genes),nrow(meta)),dimnames=list(make.unique(genes$V2),meta$X))
 stopifnot(all(colSums(x)>0))
 meta$nCount=colSums(x);meta$nFeature=colSums(x>0);meta$percentMT=100*colSums(x[grepl("^MT-",rownames(x)),])/meta$nCount
 meta$keep=meta$nFeature>=200 & meta$percentMT<25
 cat(s,ncol(x),sum(meta$keep),median(meta$nFeature),median(meta$percentMT),"\n")
 saveRDS(list(counts=x,meta=meta),paste0("work/processed/",s,".rds"))
}
for(i in 1:6) if(!file.exists(paste0("work/processed/UC",i,".rds"))){
 fs=fl[grepl(paste0("_UC-",i,"_"),fl$Name),]
 if(isTRUE(all(file.size(file.path("work/uc",fs$Name))==fs$Size))) {load_one(i);gc()}
}
ff=paste0("work/processed/UC",1:6,".rds")
if(!all(file.exists(ff))) {message("Waiting for UC matrices");quit(status=0)}
ls1=lapply(ff,readRDS);stopifnot(all(sapply(ls1,function(z)identical(rownames(z$counts),rownames(ls1[[1]]$counts)))))
x=do.call(cbind,lapply(ls1,"[[","counts"));m=do.call(rbind,lapply(ls1,"[[","meta"))
stopifnot(identical(colnames(x),m$X),ncol(x)==nrow(anno))
write.csv(m,"outputs/audit/UC_cell_QC.csv",row.names=F,fileEncoding="UTF-8")
rownames(m)=m$X
obj=CreateSeuratObject(x[,m$keep],meta.data=m[m$keep,],project="UC214695")
stopifnot(inherits(obj[["RNA"]],"Assay"))
obj=NormalizeData(obj,verbose=F)
saveRDS(obj,"work/processed/UC_Seurat_v3.rds",compress=FALSE)
print(table(m$sample,m$keep))
# Stratified proportional sample with at least one cell per observed donor x state.
set.seed(20261214)
m=m[m$keep,]
ids=unlist(lapply(split(rownames(m),interaction(m$sample,m$annotation,drop=T)),function(v)sample(v,max(1,round(length(v)*5000/nrow(m))))),use.names=F)
obj=subset(obj,cells=ids)
obj=FindVariableFeatures(obj,nfeatures=2000,verbose=F)
obj=ScaleData(obj,verbose=F)
obj=RunPCA(obj,npcs=30,verbose=F,seed.use=20261214)
obj=FindNeighbors(obj,dims=1:20,verbose=F)
stopifnot(identical(colnames(obj),rownames(obj@graphs$RNA_snn)),identical(colnames(obj),colnames(obj@assays$RNA@data)))
print(dim(obj));saveRDS(obj,"work/processed/pilot.rds",compress=FALSE)
