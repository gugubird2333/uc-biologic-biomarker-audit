out="outputs/Phase56/"
rd=function(n)read.csv(paste0(out,n,".csv"))
colors=c("#6A8192","#CE552D","#0C7977","#574F92")
names4=c("Null","Abundance","State","Both")
bars=function(v,title){
 b=barplot(v,ylim=c(0,1.18),col=colors,border=NA,names.arg=names4,cex.names=.86,axes=FALSE)
 axis(2,at=c(0,.5,1),labels=c("0","50%","100%"),las=1,cex.axis=.8)
 text(b,v+.065,sprintf("%.0f%%",v*100),cex=.88)
 title(main=title,adj=0,cex.main=1)
}
f6=function(){
 par(mfrow=c(2,2),mar=c(2.4,3.9,2.6,1),oma=c(2,0,2,0),mgp=c(1.6,.5,0),col.main="#203844",family="sans")
 a=rd("primary")
 bars(a$my_hit[a$model=="tissue"],"A   Whole tissue: myeloid enrichment")
 bars(a$my_hit[a$model=="budget"],"B   Target 10% selected: myeloid enrichment")
 bars(a$state_hit[a$model=="myeloid"],"C   Myeloid only: inflammatory monocytes")
 bars(a$state_pass[a$model=="myeloid"],"D   Panel C plus 5-20% selected")
 mtext("Donor-separated UC mixtures   |   100 cohorts per scenario",side=3,outer=T,font=2)
 mtext("Enrichment is a descriptive, one-sided cell-level screen. Each simulated cohort has 31 samples.",side=1,outer=T,cex=.86)
}
f5=function(){
 par(mfrow=c(2,2),mar=c(3.7,3.6,2.5,1),oma=c(1,0,2,0),mgp=c(2,.55,0),las=1,bty="n",family="sans")
 a=rd("reliability1000");z=rd("null1000")
 for(i in 1:4){
 v=z$auc[z$lineage==a$model[i]&z$iteration>0]
 hist(v,breaks=seq(0,1,by=.04),xlim=c(0,1),col="#9FC4C4",border="white",main=c("Whole tissue","Myeloid","Monocytes / macrophages","Stroma (exploratory)")[i],xlab="Three-fold mean AUC",ylab="Count",adj=0)
 abline(v=a$observed[i],lwd=2,col=colors[2])
 legend("topleft",legend=c(sprintf("AUC %.3f",a$observed[i]),sprintf("P %.4f",a$p[i]),sprintf("BH %.4f",a$BH[i])),bty="n",cex=.84)
 }
 mtext("Scissor   |   1,000 label permutations per model   |   Fixed tuning",side=3,outer=T,font=2)
}
for(k in 5:6){
 f=if(k==5)f5 else f6
 pdf(paste0(out,"phase",k,".pdf"),width=10,height=6.4);f();dev.off()
 png(paste0(out,"phase",k,".png"),width=1500,height=960,res=150);f();dev.off()
}
