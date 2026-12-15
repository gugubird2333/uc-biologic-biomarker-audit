o="outputs/Freeze/"
L=readRDS(paste0(o,"scores_v1.rds"));s=c(L$scores,list(Pan5=L$proxy))
z=read.csv(paste0(o,"correlations.csv"))
pal=colorRampPalette(c("#BC5F34","#FAFAF6","#83C2BB","#00575C"))(301)
labs=c("Global","Myeloid","Mono/Mac","Stroma","Arijs-5","TREM1","Pan5","NNLS")
fig=function(){
 par(mfrow=c(1,2),mar=c(5,5.4,4,1),oma=c(0,0,2,0),family="sans",xaxs="i",yaxs="i")
 for(k in unique(z$cohort)){
 v=as.matrix(z[z$cohort==k,-(1:2)])
 stopifnot(isTRUE(all.equal(unname(v),unname(t(v)))),all(diag(v)==1))
 plot.new();plot.window(c(.5,8.5),c(.5,8.5))
 for(i in 1:8)for(j in 1:8){
 r=v[i,j];rect(j-.5,8.5-i,j+.5,9.5-i,col=pal[round(100*r)+201],border="white")
 text(j,9-i,sprintf("%.2f",r),cex=.88,col=if(r>.70)"white" else "#163646")}
 axis(2,8:1,labs,las=1,tick=F,cex.axis=.88);axis(1,1:8,labs,las=2,tick=F,cex.axis=.88)
 title(paste0(k,if(k=="GSE92415")"    n = 87" else "    n = 550"),col.main="#183B46")
 }
 mtext("Baseline Spearman correlations   |   Six scores and two myeloid abundance measures",outer=T,font=2,col="#183B46")
}
pdf(paste0(o,"correlations.pdf"),width=12,height=6.3);fig();dev.off()
png(paste0(o,"correlations.png"),width=1920,height=1008,res=160);fig();dev.off()
# Separate matched-panel analysis only. Never substitute these scores for primary v1 in the RCTs.
cov=read.csv(paste0(o,"coverage.csv"))
omit=unique(unlist(strsplit(cov$missing,"|",fixed=T)))
ss=lapply(s,setdiff,y=omit)
print(lengths(ss))
write.csv(do.call(rbind,lapply(names(ss),function(j)data.frame(score=j,gene=ss[[j]],weight=1/length(ss[[j]])))),paste0(o,"common_only_genes.csv"),row.names=F)
T=NULL
for(k in unique(cov$cohort)){
 x=if(k%in%unique(z$cohort))readRDS(paste0("work/b/",k,".rds"))$m else readRDS(paste0("work/processed/",k,".rds"))
 G=unique(unlist(ss));stopifnot(all(G%in%rownames(x)))
 R=apply(x,2,function(v)rank(v)[G]/length(v))
 Q=sapply(ss,function(g)colMeans(R[g,,drop=FALSE]))
 if(k%in%unique(z$cohort)){
  a=read.csv(paste0(o,k,"_frozen.csv"))
  stopifnot(identical(a$gsm,colnames(x)),max(abs(Q[,5:7]-as.matrix(a[,names(ss)[5:7]])))<1e-10)
 }
 T=rbind(T,data.frame(cohort=k,key=colnames(x),Q,row.names=NULL))
}
stopifnot(nrow(T)==715,all(is.finite(as.matrix(T[,-(1:2)]))))
write.csv(T,paste0(o,"common_only_scores.csv"),row.names=FALSE)

