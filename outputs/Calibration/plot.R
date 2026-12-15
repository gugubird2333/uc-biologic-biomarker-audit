o="outputs/Calibration/"
a=read.csv(paste0(o,"rates.csv"))
plotall=function(){
 par(mfrow=c(1,2),family="Arial",mar=c(3.2,3.8,2.7,.9),oma=c(2.3,.3,.2,.3),mgp=c(1.95,.42,0),tcl=-.22,las=1,bty="n",cex=1,fg="#183348",col.axis="#183348",col.lab="#183348")
 for(i in 1:2){
 d=a[a$model==c("tissue","budget")[i],];d=d[match(c("A","B"),d$scenario),]
 plot(0,type="n",xlim=c(.45,2.55),ylim=c(-4,112),xaxs="i",yaxs="i",axes=FALSE,xlab="",ylab="")
 abline(h=seq(0,100,25),col="#DEE6EC",lwd=.7)
 abline(h=5,col="#6A8192",lty=3)
 axis(2,seq(0,100,25),paste0(seq(0,100,25),"%"),cex.axis=.86,lwd=0)
 axis(1,1:2,c("Null","Abundance shift"),tick=FALSE,cex.axis=.9)
 mtext(c("A","B")[i],3,line=1.05,adj=0,font=2,cex=1.24,col="#183348")
 mtext(c("10-fold cross-validation","Target of 10% selected")[i],3,line=1.05,adj=.46,font=2,cex=1,col="#183348")
 for(k in 1:2){
  xx=1:2+c(-.18,.18)[k];v=if(k==1)d$raw else d$calibrated
  cc=c("#A8BCC9","#096C73")[k]
  rect(xx-.15,0,xx+.15,v,col=cc,border=NA)
  text(xx,pmax(v+5,10),paste0(v,"%"),col="#183348",font=2,cex=.85)
 }
 }
 par(fig=c(0,1,0,1),oma=rep(0,4),mar=rep(0,4),new=T)
 plot.new();legend("bottom",c("Cell-level screen","Label permutation","5% reference"),col=c("#A8BCC9","#096C73","#6A8192"),lty=c(1,1,3),lwd=c(7,7,1),horiz=T,bty="n",cex=.88,text.col="#183348",inset=.015)
}
ragg::agg_png(paste0(o,"enrichment.png"),width=7,height=4.2,units="in",res=300,pointsize=10);plotall();dev.off()
cairo_pdf(paste0(o,"enrichment.pdf"),width=7,height=4.2,family="Arial",pointsize=10);plotall();dev.off()

