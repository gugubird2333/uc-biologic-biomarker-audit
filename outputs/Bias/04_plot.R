o="outputs/Bias/"
rd=function(f)read.csv(paste0(o,f,".csv"))
p=rd("pool")[c(1,2,5,3,4,6,7),];s=rd("leakage");s=s[s$model=="ridge",];t=rd("transfer")
col=c("#096C73","#C45124","#665497");ink="#183348"
fig=function(){
 par(mfrow=c(2,2),mar=c(4,9.2,3,1),las=1,bty="n",family="sans",col.axis=ink,col.lab=ink,col.main=ink,mgp=c(2.35,.55,0),cex.axis=.87)
 plot(0,type="n",ylim=c(.6,7.4),xlim=c(.48,1),xlab="AUC with 95% bootstrap interval",ylab="",yaxt="n",main="A   Counting paired records",adj=0)
 axis(2,7:1,c("47 independent","17 clustered pairs","21 clustered pairs","17 keep 16879","17 keep 73661","21 keep 16879","21 keep 73661"),tick=F)
 abline(v=.5,col="grey70",lty=2);abline(h=4.5,col="grey85")
 cc=c(ink,col[1:2],rep(col[1:2],each=2))
 segments(p$lo,7:1,p$hi,7:1,col=cc,lwd=2);points(p$auc,7:1,pch=19,col=cc)
 par(mar=c(4,4.2,3,1.5))
 plot(0,type="n",xlim=c(0,100),ylim=c(0,.5),ylab="Mean paired AUC difference",xlab="Test cases represented in training (%)",main="B   Controlled overlap",adj=0)
 for(i in 1:3){a=s[s$rule==c("stable","mnn","exact")[i],];lines(100*a$fraction,a$mean_diff,col=col[i],type="o",pch=c(16,1,17)[i],lwd=2)}
 legend("topleft",c("17 longitudinal pairs","21 baseline pairs","Exact copies (92415)"),col=col,lwd=2,pch=c(16,1,17),bty="n",cex=.8)
 par(mar=c(4,9.2,3,1))
 plot(0,type="n",xlim=c(.5,1),ylim=c(.35,6.6),yaxt="n",ylab="",xlab="AUC in test cohort",main="C   Transfer across studies",adj=0)
 axis(2,6:1,paste(t$train,"to",t$test),tick=F);abline(h=3.5,col="grey85")
 segments(t$ridge,6:1,t$centroid,6:1,col="grey70",lwd=2)
 points(t$ridge,6:1,pch=16,col=col[2]);points(t$centroid,6:1,pch=17,col=col[1])
 legend("bottomright",c("Ridge","Centroid"),pch=c(16,17),col=col[2:1],bty="n",cex=.78)
 par(mar=c(4,4.2,3,1.5))
 a=rd("disjoint")
 plot(0,type="n",xlim=c(0,100),ylim=c(0,.19),ylab="Mean paired AUC difference",xlab="Test cases represented in training (%)",main="D   Disjoint chromosomes",adj=0)
 for(i in 0:1){z=a[a$match_parity==i,];lines(z$fraction*100,z$delta_ridge,type="o",col=col[i+1],pch=16+i,lwd=2)}
 legend("topleft",c("Match even, fit odd","Match odd, fit even"),col=col[1:2],lwd=2,pch=16:17,bty="n",cex=.82)
}
pdf(paste0(o,"bias.pdf"),width=11,height=8);fig();dev.off()
png(paste0(o,"bias.png"),width=1760,height=1280,res=160);fig();dev.off()
