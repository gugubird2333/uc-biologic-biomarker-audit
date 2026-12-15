options(Seurat.object.assay.version="v3")
suppressPackageStartupMessages(library(Scissor))
m=readRDS("work/processed/GSE23597.rds")
b=readRDS("work/processed/baseline.rds");b=b[b$gse=="GSE23597",]
stopifnot(identical(colnames(m),b$patient))
ref=readRDS("work/processed/classes.rds")
rerun=function(seed){
 obj=readRDS("work/processed/UC_Seurat_v3.rds");meta=obj[[]]
 set.seed(seed)
 ids=unlist(lapply(split(rownames(meta),interaction(meta$sample,meta$annotation,drop=T)),function(v)sample(v,max(1,round(length(v)*5000/nrow(meta))))),use.names=F)
 obj=subset(obj,cells=ids)
 obj=FindVariableFeatures(obj,nfeatures=2000,verbose=F)
 obj=ScaleData(obj,verbose=F);obj=RunPCA(obj,npcs=30,verbose=F,seed.use=seed)
 obj=FindNeighbors(obj,dims=1:20,verbose=F)
 use=intersect(rownames(m),rownames(obj)[Matrix::rowSums(obj@assays$RNA@counts>0)>=10])
 obj=subset(obj,features=use)
 tmp=tempfile(tmpdir="work",fileext=".RData")
 on.exit(unlink(tmp))
 fit=Scissor(m[use,],obj,b$NR,tag=c("R","NR"),alpha=.005,family="binomial",Save_file=tmp)
 pos=fit$Coefs>0;anno=obj$annotation
 common=intersect(ref$cell,colnames(obj));in0=ref$coef[match(common,ref$cell)]>0;in1=pos[match(common,colnames(obj))]
 res=data.frame(seed=seed,n=length(pos),positive=sum(pos),negative=sum(fit$Coefs<0),selected=mean(fit$Coefs!=0),overlap=length(common),Jaccard=sum(in0&in1)/sum(in0|in1),mono_fraction=mean(pos[anno=="Inflammatory monocytes"]),IDA_fraction=mean(pos[anno=="IDA macrophage"]))
 print(res);res
}
tab=NULL
for(seed in 20261215:20261216){tab=rbind(tab,rerun(seed));gc();write.csv(tab,"outputs/pilot/resampling.csv",row.names=FALSE)}
