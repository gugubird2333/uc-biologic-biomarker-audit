source("outputs/Phase1B/scripts/common.R")
suppressPackageStartupMessages(library(Seurat))
u=readRDS("outputs/UC_Seurat_v3.rds")
x=u@assays$RNA@counts
g=intersect(rownames(readRDS("work/processed/GSE23597.rds")),unique(rd("probes")$gene))
g=intersect(g,rownames(x));g=setdiff(g[!grepl("^(MT-|RPS[0-9]|RPL[0-9]|IG[HKL][VDJC]|TR[ABDG][VJ]|HBA|HBB|MALAT1$)",g)],exclude)
x=x[g,];sigs=list();pair=NULL;cc=NULL
for(k in panel){
 z=rd(paste0(k,"_main"))$z;cc=rbind(cc,z)
 y=x[,z$cell];pos=z$coef>0
 d=list()
 for(a in sort(unique(z$sample))){
  i=which(z$sample==a&pos);j=which(z$sample==a&z$coef==0)
  pair=rbind(pair,data.frame(lineage=k,donor=a,pos=length(i),background=length(j),neg=sum(z$sample==a&z$coef<0)))
  if(min(length(i),length(j))>=5){
    cpm=function(ix)log2(1+1e6*Matrix::rowSums(y[,ix,drop=FALSE])/sum(z$nCount[ix]))
    d[[a]]=cpm(i)-cpm(j)
  }
 }
 if(length(d)<3)next
 d=do.call(cbind,d)
 ok=rowMeans(d>0)>=.75&rowMeans(d)>0&Matrix::rowMeans(y[,pos,drop=F]>0)>=.1
 genes=head(names(sort(rowMeans(d)[ok],decreasing=T)),30)
 if(length(genes)<10)next
 sigs[[k]]=genes
 wt(data.frame(gene=genes,average=rowMeans(d)[genes],d[genes,,drop=F]),paste0("signature_",k))
}
wt(pair,"pairs");wt(cc,"main_cells");sv(sigs,"signatures");print(pair);print(sigs)
# Does the signal cut across states rather than separate cells of one annotation?
t=as.data.frame(table(cc$lineage,cc$annotation,ifelse(cc$coef>0,"positive",ifelse(cc$coef==0,"background","negative"))))
names(t)=c("lineage","annotation","class","n")
wt(t[t$n>0,],"composition")

