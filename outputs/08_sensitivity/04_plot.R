o='outputs/08_sensitivity/'
d=read.csv(paste0(o,'sensitivity.csv'));n=read.csv(paste0(o,'reference_draws.csv'))
d$mean_without112=unlist(lapply(c('B1','B2'),function(k)colMeans(n[n$model==k&n$draw!=112,-(1:2)])))
d$any_without112=unlist(lapply(c('B1','B2'),function(k)colMeans(n[n$model==k&n$draw!=112,-(1:2)]>0)))
write.csv(d[,c('model','label','mean','mean_without112','nonzero','any_without112')],paste0(o,'omit112.csv'),row.names=FALSE)
print(max(abs(d$mean-d$mean_without112)));print(max(abs(d$nonzero/500-d$any_without112)))
teal='#096C73';blue='#6A8192';rust='#C45124';ink='#18354A'
draw=function(){
 par(mfrow=c(2,2),mar=c(3.5,3.4,2.45,.8),las=1,mgp=c(1.75,.45,0),tcl=-.2,bty='n',family='Arial',cex=1,cex.axis=.9,cex.lab=.95,col=ink,col.axis=ink,col.lab=ink)
 pane=function(title,y,lim,lab){
 plot(1:5,y,type='n',axes=FALSE,ylim=c(0,lim),xlim=c(.9,5.1),xlab='',ylab=lab)
 at=pretty(c(0,lim),4);at=at[at<=lim];abline(h=at,col='#E5EAEE');axis(2,at)
 mtext(substr(title,1,1),3,adj=0,at=.08,line=.8,font=2,cex=1.28,col=ink)
 mtext(substring(title,3),3,adj=0,line=.84,font=2,cex=1.02,col=ink)
 }
 for(j in 1:2){
 x=subset(d,model=='B1');x=if(j==1)x[3:7,]else x[8:12,]
 pane(c('A Adjusted threshold grid','B Exploratory tail grid')[j],x$mean,c(1.35,63)[j],'Baseline pairs')
 axis(1,1:5,if(j==1)c('0.10','0.25','0.50','0.75','1.00')else c('0.5','1','2.5','5','10'))
 mtext(c('bonf.prob (default 0.50)','Unadjusted tail area (%)')[j],1,line=2,cex=.95)
 lines(1:5,x$pre,type='b',col=teal,pch=16,lwd=1.6)
 lines(1:5,x$mean,type='b',col=rust,pch=17,lwd=1.5,lty=2)
 legend('topleft',c('Target','Reference mean'),text.col=ink,col=c(teal,rust),pch=c(16,17),lty=1:2,bty='n',cex=.86)
 }
 for(j in 1:2){
 x=subset(d,model==paste0('B',j))[8:12,]
 pane(c('C Residual MNN: ComBat on','D Residual MNN: ComBat off')[j],x$remaining_obs,20,'Repeated pairs')
 axis(1,1:5,c('0.5','1','2.5','5','10'))
 mtext('Unadjusted tail area (%)',1,line=2,cex=.95)
 lines(1:5,x$remaining_obs,type='b',col=teal,pch=16,lwd=1.6)
 lines(1:5,x$remaining_expected,type='b',col=blue,pch=15,lty=2,lwd=1.5)
 text(1:5,x$remaining_obs,x$remaining_obs,pos=3,cex=.85)
 legend('top',c('Observed','Relinked mean'),col=c(teal,blue),pch=c(16,15),lty=1:2,bty='n',cex=.82,horiz=TRUE,inset=-.035)
 }}
ragg::agg_png(paste0(o,'Threshold_sensitivity.png'),width=7,height=5.5,units='in',res=300,pointsize=9);draw();dev.off()
cairo_pdf(paste0(o,'Threshold_sensitivity.pdf'),width=7,height=5.5,pointsize=9);draw();dev.off()
