if(file.exists("outputs/IG_pair_v3/samples.csv"))setwd("outputs/IG_pair_v3")
v=subset(read.csv("samples.csv"),cohort=="GSE73661");w=read.csv("visit.csv");q=read.csv("boxes.csv")
e=read.csv("effects.csv");l=read.csv("limma.csv")
ink="#183348";teal="#096C73";brick="#C45124";grey="#6A8192";purple="#685197"
draw=function(){
 par(oma=c(4.13,0,0,0),family="Arial",mar=c(2.65,3.9,2.25,.9),mgp=c(1.9,.48,0),tcl=-.22,fg=ink,col=ink,col.axis=ink,col.lab=ink,cex.axis=.9,bty="l",las=1)
 layout(matrix(1:4,2,byrow=T),heights=c(.89,1.11))
 hd=function(i,b){mtext(LETTERS[i],3,at=par("usr")[1]-.113*diff(par("usr")[1:2]),adj=0,line=.8,font=2,cex=1.22);mtext(b,3,at=par("usr")[1],adj=0,line=.8,font=2,cex=1.02)}
 for(i in 1:2){
 g=c("IGFBP5","C11orf96")[i]
 vals=list(v[v$group=="R",g],v[v$group=="NR",g],w[w$group=="R",g],w[w$group=="NR",g])
 x=c(1,2,3.6,4.6);lim=if(i==1)c(5.95,12.15) else c(7,8.65)
 plot(0,type="n",xlim=c(.4,5.3),ylim=lim,xaxt="n",xlab="",ylab="Expression (GPL6244)")
 hd(i,g);axis(1,x,rep(c("R (8)","NR (15)"),2));mtext(c("Week 0","Week 4–6"),1,at=c(1.5,4.1),line=1.63,cex=.87)
 abline(v=2.8,col="#DFE5E9")
 for(j in 1:4){
 a=vals[[j]];b=quantile(a);cl=c(grey,teal)[1+(j-1)%%2]
 segments(x[j],b[1],x[j],b[5],col=cl)
 rect(x[j]-.3,b[2],x[j]+.3,b[4],col=if(j%%2)"#E6EDF1" else "#D2EEEE",border=cl)
 segments(x[j]-.3,b[3],x[j]+.3,b[3],col=cl,lwd=1.6)
 points(x[j]+rep(c(-.16,.16,0),length.out=length(a)),sort(a),pch=16,col=cl,cex=.53)
 points(x[j]+.39,q$median[which(q$gene==g)[1+(j-1)%%2]],pch=18,col=brick,cex=1.15)
 }
 sub=e[e$gene==g&e$removed==0&e$set%in%c("W0","W4-6"),]
 text(c(1.5,4.1),lim[2]-.03*diff(lim),ifelse(sub$P<.001,"Raw P < 0.001",sprintf("Raw P = %.3f",sub$P)),cex=.92)
 }
 par(mar=c(2.85,10.2,2.2,1.1))
 for(i in 3:4){
 if(i==3){
 a=subset(e,set%in%c("W0","W4-6") & removed%in%c(0,17,21));a=a[order(a$gene=="C11orf96",a$set,a$removed),]
 stopifnot(nrow(a)==12,all(a$NR==rep(c(15,3,0),4)),all(a$R==rep(c(8,3,2),4)),all(is.na(a$delta)==(a$removed==21)))
 a$N=a$NR+a$R
 a$BH4=NA_real_;ii=a$removed==0;a$BH4[ii]=p.adjust(a$P[ii],"BH")
 write.csv(a,"validation_scenarios.csv",row.names=FALSE,na="")
 lim=c(-2,4.6);labs=ifelse(a$set=="W0","W0","W4–6")
 }else{
 a=subset(l,unit=="patient"&method=="ComBat_protected"&drop!=19);a=a[order(a$gene=="C11orf96",a$drop),];a$delta=a$logFC;a$L=a$CI.L;a$U=a$CI.R;a$N=a$n;a$removed=a$drop
 stopifnot(all(a$tested==20845),all(a$N==rep(c(46,29,25),2)))
 lim=c(-.1,1.45)
 }
 n=nrow(a)/2;y=if(i==3)c(13:8,6:1) else c(12,10,8,5,3,1)
 plot(0,type="n",xlim=lim,ylim=c(.4,14.55),yaxt="n",ylab="",xlab=if(i==3)"Mean difference (NR − R)" else "limma log2 fold change (NR − R)")
 usr=par("usr");left=usr[1]-.515*diff(usr[1:2])
 mtext(LETTERS[i],3,at=left,adj=0,line=.65,font=2,cex=1.22)
 mtext(if(i==3)"Validation   GSE73661" else "Discovery   GSE12251 + GSE16879",3,at=left+.105*diff(usr[1:2]),adj=0,line=.65,font=2,cex=1.02)
 abline(v=0,lty=2,col=grey)
 disp=ifelse(a$removed==0,"All",paste("Drop",a$removed))
 xt=function(xx,yy,ss,...){text(usr[1]+xx*diff(usr[1:2]),yy,ss,xpd=NA,...)}
 for(k in 1:2){
 yy=c(14,7)[k]
 xt(-.515,yy,c("IGFBP5","C11orf96")[k],font=2,adj=0,cex=.92)
 xt(-.045,yy,"n",font=2,adj=1,cex=.9)
 }
 if(i==3){
 xt(-.515,y,labs,adj=0,cex=.86)
 for(yy in y[a$removed==21]){
 rect(usr[1],yy-.44,usr[2],yy+.44,col="#FDF2EC",border=NA)
 text(mean(lim),yy,"Not estimable (0 NR, 2 R)",cex=.86,col="#994018")
 }
 }else{
 xt(-.045,y+0,"",adj=1)
 }
 xt(if(i==3)-.326 else -.515,y,disp,adj=0,cex=.86)
 xt(-.045,y,a$N,adj=1,cex=.86)
 cl=rep(c(teal,purple),each=n)
 segments(a$L,y,a$U,y,col=cl,lwd=1.35);points(a$delta,y,pch=16,col=cl,cex=.93)
 if(i==4)text(a$delta,y+.62,sprintf("q = %.3f",a$adj.P.Val),cex=.85,col=ink)
 }
 mtext("C–D   Drop 17 excludes longitudinal matches. Drop 21 excludes all baseline matches.",side=1,outer=TRUE,adj=.045,line=.43,cex=.86,col=ink)
 mtext("D   Only GSE16879 matches to GSE73661 are removed. All 22 GSE12251 participants remain.",side=1,outer=TRUE,adj=.045,line=1.49,cex=.86,col=ink)
 mtext("D   q values use Benjamini–Hochberg adjustment across 20,845 genes separately in each scenario.",side=1,outer=TRUE,adj=.045,line=2.55,cex=.86,col=ink)
}
ragg::agg_png("Figure5G_audit.png",width=7,height=5.8,units="in",pointsize=9,res=300);draw();dev.off()
cairo_pdf("Figure5G_audit.pdf",width=7,height=5.8,pointsize=9);draw();dev.off()



