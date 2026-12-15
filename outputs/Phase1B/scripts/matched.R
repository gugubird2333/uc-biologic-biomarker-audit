source("outputs/Phase1B/scripts/common.R")
suppressPackageStartupMessages(library(Seurat))
u=readRDS("outputs/UC_Seurat_v3.rds")
allpairs=NULL
for(k in names(rd("signatures"))){
 z=rd(paste0(k,"_main"))$z
 z$score=Matrix::colMeans(u@assays$RNA@data[rd("signatures")[[k]],z$cell,drop=F])
 for(i in split(seq_len(nrow(z)),interaction(z$sample,z$annotation,drop=TRUE))){
 a=i[z$coef[i]>0];b=i[z$coef[i]==0];if(!length(a)||!length(b))next
 mt=abs(outer(z$percentMT[a],z$percentMT[b],"-"));dep=abs(outer(log(z$nCount[a]),log(z$nCount[b]),"-"))
 cost=(mt/3)^2+(dep/log(1.4))^2;cost[mt>3|dep>log(1.4)]=Inf
 while(any(is.finite(cost))){
 ix=which(cost==min(cost),arr.ind=TRUE)[1,];p=a[ix[1]];q=b[ix[2]]
 allpairs=rbind(allpairs,data.frame(lineage=k,donor=z$sample[p],annotation=z$annotation[p],positive=z$cell[p],background=z$cell[q],MT_diff=z$percentMT[p]-z$percentMT[q],UMI_ratio=z$nCount[p]/z$nCount[q],score_difference=z$score[p]-z$score[q]))
 cost[ix[1],]=Inf;cost[,ix[2]]=Inf
 }
 }
}
wt(allpairs,"matched_pairs")
ag=aggregate(score_difference~lineage+donor,allpairs,mean)
ag$n=aggregate(score_difference~lineage+donor,allpairs,length)$score_difference
print(ag);wt(ag,"matched_donors")
