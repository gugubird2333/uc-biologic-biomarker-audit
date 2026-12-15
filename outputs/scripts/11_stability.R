options(Seurat.object.assay.version="v3")
suppressPackageStartupMessages(library(Scissor))
cs=readRDS("work/processed/classes.rds")
fit=readRDS("work/processed/fit.rds")
base=new.env()
load("work/processed/Scissor_cache.RData",envir=base)
stopifnot(identical(cs$cell,colnames(base$X)))
out=NULL
for(drop in c(sort(unique(cs$sample)),"none_a01","none_a02","none_a05")){
 idx=cs$sample!=drop
 a=switch(drop,none_a01=.01,none_a02=.02,none_a05=.05,fit$para$alpha)
 X=base$X[,idx];Y=base$Y;network=base$network[idx,idx]
 tmp=tempfile(fileext=".RData",tmpdir="work")
 save(X,Y,network,file=tmp,compress=FALSE)
 u=Scissor(alpha=a,family="binomial",Load_file=tmp,tag=c("R","NR"))
 unlink(tmp)
 pos=cs$cell[idx]%in%u$Scissor_pos
 ref=cs$coef[idx]>0
 marker=cs$annotation[idx]
 out=rbind(out,data.frame(exclude=drop,alpha=a,n=sum(idx),positive=sum(pos),negative=length(u$Scissor_neg),selected=mean(u$Coefs!=0),Jaccard=sum(pos&ref)/sum(pos|ref),mono_fraction=mean(pos[marker=="Inflammatory monocytes"]),IDA_fraction=mean(pos[marker=="IDA macrophage"])))
 write.csv(out,"outputs/pilot/stability.csv",row.names=FALSE)
 print(tail(out,1));gc()
}
