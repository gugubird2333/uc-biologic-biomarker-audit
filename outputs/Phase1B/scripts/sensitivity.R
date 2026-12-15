source("outputs/Phase1B/scripts/common.R")
suppressPackageStartupMessages(library(Seurat))
u=readRDS("outputs/UC_Seurat_v3.rds");sig=rd("signatures")
tab=NULL;qc=NULL
for(k in panel){
 a=rd(paste0(k,"_main"))$z
 a$score=if(k%in%names(sig))Matrix::colMeans(u@assays$RNA@data[sig[[k]],a$cell]) else NA_real_
 for(mode in c("main","mt15","mt10","adjust")){
 l=rd(paste(k,mode,sep="_"));z=l$z;tab=rbind(tab,l$tab)
 ref=a[match(z$cell,a$cell),];p=z$coef>0;r=ref$coef>0;bg=z$coef==0;z$score=ref$score
 dif=vapply(split(seq_len(nrow(z)),z$sample),function(i){
  if(sum(p[i])<5||sum(bg[i])<5)return(NA_real_)
  mean(z$score[i[p[i]]])-mean(z$score[i[bg[i]]])
 },numeric(1))
 adj=if(any(p)&&any(bg)&&any(is.finite(z$score)))coef(lm(score~positive+factor(sample)+percentMT+log1p(nCount),data=transform(z,positive=as.numeric(p)),subset=coef>=0))[2] else NA_real_
 qc=rbind(qc,data.frame(lineage=k,mode=mode,n=nrow(z),pos=sum(p),background=sum(bg),Jaccard=sum(p&r)/sum(p|r),posMT=median(z$percentMT[p]),bgMT=median(z$percentMT[bg]),posUMI=median(z$nCount[p]),bgUMI=median(z$nCount[bg]),paired=sum(!is.na(dif)),support=sum(dif>0,na.rm=T),score_delta=mean(dif,na.rm=TRUE),adjusted_score_delta=adj))
 }
}
wt(tab,"alpha_grid");wt(qc,"QC_sensitivity");print(qc)
