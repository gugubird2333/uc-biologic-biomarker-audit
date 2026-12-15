o='outputs/08_overlap/'
D=read.csv(paste0(o,'draws.csv'));H=read.csv(paste0(o,'S8B_negative.csv'));T=read.csv(paste0(o,'S8C_target.csv'));S=read.csv(paste0(o,'S8A_positive.csv'));keys=c('A','B1','B2','C')
plot8=function(){
 ink='#18354A';teal='#096C73';grey='#6A8192';rust='#C45124'
 par(mfrow=c(2,2),mar=c(2.8,3.1,2.6,.9),mgp=c(1.6,.45,0),tcl=-.2,las=1,bty='n',family='Arial',col=ink,col.axis=ink,col.lab=ink,cex=1,cex.axis=.89,cex.lab=.96)
 tag=function(a,b){mtext(a,3,line=.8,adj=0,at=par('usr')[1]-.13*diff(par('usr')[1:2]),font=2,cex=1.28,col=ink);mtext(b,3,line=.85,adj=0,font=2,cex=1.02,col=ink)}
 plot(0,type='n',xlim=c(.5,4.5),ylim=c(.5,2.5),axes=FALSE,xlab='',ylab='',xaxs='i')
 for(i in 1:8){j=(i-1)%%4+1;h=if(i<=4)2 else 1;rect(j-.48,h-.47,j+.48,h+.47,col=if(S$TP[i])teal else '#E6EDF1',border=NA);text(j,h,paste0(S$TP[i],'/',S$expected[i]),col=if(S$TP[i])'white' else ink,cex=.93)}
 axis(1,1:4,keys,tick=FALSE);axis(2,1:2,c('ACT1','GSM*'),tick=FALSE,cex.axis=.78);tag('A','Reference pairs recovered')
 plot(0,type='n',xlim=c(-.5,12.5),ylim=c(.4,4.6),axes=FALSE,xlab='Candidate pairs per draw',ylab='')
 for(i in 1:4){a=table(D[[keys[i]]]);points(as.numeric(names(a)),rep(5-i,length(a)),pch=16,cex=.3+3.4*sqrt(as.numeric(a)/500),col=if(i==4)teal else grey);text(12,5-i,paste0(H$nonzero[i],'/500'),adj=1,cex=.8,col=ink,pos=if(i<4)NULL else 3)}
 axis(1,seq(0,12,2));axis(2,1:4,rev(keys),tick=FALSE);tag('B','Independent trial draws')
 plot(0,type='n',xlim=c(.4,4.6),ylim=c(-1,25),axes=FALSE,xlab='',ylab='Candidate pairs')
 axis(1,1:4,keys,tick=F);axis(2,seq(0,20,5));abline(h=0,col='#DCE5E9')
 for(i in 1:4){a=c(T$baseline[i],T$followup[i]);xx=i+c(-.17,.17);rect(xx-.14,0,xx+.14,a,col=c(teal,grey),border=NA);text(xx,a+1.6,a,cex=.88)}
 legend('topleft',c('Baseline','Follow-up'),fill=c(teal,grey),border=NA,bty='n',cex=.9);tag('C','Target cohort pair')
 plot(0,type='n',xlim=c(0,24),ylim=c(.4,2.75),axes=FALSE,xlab='Reciprocal pairs',ylab='')
 for(i in 1:2){a=c(19,21)[i];rect(0,i-.27,17,i+.27,col=teal,border=NA);rect(17,i-.27,a,i+.27,col=rust,border=NA);text(c(8.5,(17+a)/2),i,c(17,a-17),col='white',font=2);text(a+1.8,i,a,cex=.9)}
 axis(2,1:2,c('Post','Pre'),tick=FALSE);axis(1,seq(0,20,5));legend('topleft',c('Both visits','One visit'),fill=c(teal,rust),border=NA,bty='n',horiz=TRUE,cex=.86);tag('D','Longitudinal overlap of C')
}
ragg::agg_png(paste0(o,'Figure_S4.png'),width=7,height=5.1,units='in',res=300,pointsize=9);plot8();dev.off()
cairo_pdf(paste0(o,'Figure_S4.pdf'),width=7,height=5.1,pointsize=9);plot8();dev.off()
