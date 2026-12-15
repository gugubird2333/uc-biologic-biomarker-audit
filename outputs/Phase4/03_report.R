source("outputs/Phase4/common.R")
R=read.csv(paste0(out,"joint.csv"))
V=read.csv(paste0(out,"cv.csv"))
S=read.csv(paste0(out,"separate.csv"))
A=read.csv(paste0(out,"auc.csv"))
B=NULL
for(e in ep)for(t in tracks)for(s in scores){
 a=subset(R,endpoint==e&track==t&score==s&method=="ML")
 v=subset(V,endpoint==e&track==t&score==s)
 h=subset(A,endpoint==e&active==1&score==s)
 stopifnot(nrow(a)==3,nrow(v)==1,nrow(h)==1,abs(a$OR[1]/a$OR[2]-a$OR[3])<1e-7)
 fmt=function(i)sprintf("%.2f (%.2f-%.2f)",a$OR[i],a$lo[i],a$hi[i])
 B=rbind(B,data.frame(endpoint=e,track=t,score=s,active=fmt(1),active_p=a$p[1],active_q=a$BH[1],placebo=fmt(2),placebo_p=a$p[2],ratio=fmt(3),interaction_p=a$p[3],interaction_q=a$BH[3],score_AUC=h$auc,base_cv=v$AUC-v$dAUC,full_cv=v$AUC,delta=v$dAUC,dBrier=v$dBrier))
}
wt(B,"summary")
print(aggregate(cbind(interaction_p,interaction_q)~track,subset(B,endpoint!=ep[3]),min))
print(subset(B,endpoint==ep[2]&track=="NNLS"&score%in%c("global","Arijs5")),digits=5)
cols=c("#116A6F","#B45027","#40567B")
labs=c("Global","Myeloid","Mono/Mac","Stroma*","Arijs-5","TREM1")
fig=function(t){
 par(mfrow=c(2,3),mar=c(3.3,6.2,3.4,1),oma=c(2,0,2,0),las=1,bty="n",mgp=c(1.9,.45,0),col.axis="#203544",family="sans")
 for(i in 1:2)for(j in 1:3){
  a=subset(R,track==t&endpoint==ep[i]&method=="ML"&term==c("active","placebo","interaction")[j])
  a=a[match(scores,a$score),]
  plot(NA,xlim=c(.09,12),ylim=c(.55,6.45),log="x",axes=F,xlab=c("OR per SD","OR per SD","Ratio of ORs")[j],ylab="")
  axis(1,at=c(.125,.25,.5,1,2,4,8),labels=c("1/8","1/4","1/2","1","2","4","8"),cex.axis=.85)
  axis(2,6:1,labs,tick=F,cex.axis=.88)
  abline(v=1,lty=2,col="#667784");abline(h=6:1,col="#EDF0F2")
  segments(a$lo,6:1,a$hi,6:1,col=cols[j],lwd=2)
  points(a$OR,6:1,pch=16,col=cols[j],cex=1.15)
  title(c(c("Golimumab","Ustekinumab")[i],"Placebo","Score x treatment")[j],col.main=cols[j],line=1.6)
  mtext(c("W6 nonresponse","W8 nonremission")[i],side=3,line=.2,cex=.76)
  stopifnot(min(a$lo)>.09,max(a$hi)<12)
 }
 mtext(paste("UC induction trials   |   Adjustment:",t,"  |   Joint logistic model, 95% CI"),outer=T,side=3,font=2)
 mtext("* Exploratory. Mayo also included for golimumab. Interaction = active OR / placebo OR.",outer=T,side=1,cex=.85)
}
for(t in tracks){
 pdf(paste0(out,t,".pdf"),width=12,height=7.1);fig(t);dev.off()
 png(paste0(out,t,".png"),width=1920,height=1136,res=160);fig(t);dev.off()
}
