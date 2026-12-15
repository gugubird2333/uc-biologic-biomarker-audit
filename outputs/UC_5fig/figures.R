# Re-create six two-column figures from the accompanying summary data.
# Rscript figures.R [optional figure numbers, e.g. 1 4]
# Geometry in PostScript points (1/72 inch). Each cowplot layer is a grid panel.
suppressPackageStartupMessages({library(grid);library(cowplot)})
stopifnot(requireNamespace("ragg",quietly=TRUE),capabilities("cairo"))
arg=commandArgs(FALSE); farg=grep("^--file=",arg,value=TRUE)
if(length(farg)) setwd(dirname(normalizePath(sub("^--file=","",farg[1]))))
for(dir in c("PNG","PDF")) dir.create(dir,showWarnings=FALSE)
font="Arial"
rd=function(f)read.csv(file.path("data",paste0(f,".csv")))
ink="#183348";teal="#096C73";brick="#C45124";ref="#6A8192";violet="#665497"
pale="#A6BBC7";rule="#DDE5E9";soft="#F2F6F8";axiscol="#8296A4"
W=504
X=function(x) unit(x,"bigpts")
Y=function(y) unit(1,"npc")-X(y)
G=new.env(parent=emptyenv())
begin=function(H){
 G$H=H
 G$canvas=cowplot::ggdraw()
 G$l=list()
}
add=function(g)G$l[[length(G$l)+1L]]=g
panel=function(){
 g=gTree(children=do.call(gList,G$l))
 G$canvas=G$canvas+cowplot::draw_grob(g,clip="off")
 G$l=list()
}
txt=function(x,y,s,pt=7.8,color=ink,b=FALSE,j=0,rot=0){
 add(textGrob(s,X(x),Y(y),hjust=j,vjust=.5,rot=rot,
    gp=gpar(col=color,fontfamily=font,fontsize=pt,fontface=if(b)2 else 1)))
}
line=function(x,y,x1,y1,col=rule,w=.5,dash=1){
 add(segmentsGrob(X(x),Y(y),X(x1),Y(y1),gp=gpar(col=col,lwd=w*4/3,lty=dash,lineend="butt")))
}
boxg=function(l,t,r,b,c,edge=NA,lw=.4){
 add(rectGrob(X(l),Y(t),X(r-l),X(b-t),just=c("left","top"),
    gp=gpar(fill=c,col=edge,lwd=lw*4/3)))
}
dot=function(x,y,c,sz=4.3,shape=21,edge="white",lw=.45){
 # standard circle, square, diamond and triangle use explicit geometry
 if(shape==21) add(circleGrob(X(x),Y(y),r=X(sz/2),gp=gpar(fill=c,col=edge,lwd=lw*4/3)))
 else if(shape==22)boxg(x-sz/2,y-sz/2,x+sz/2,y+sz/2,c,edge,lw)
 else for(i in seq_along(x)){
   dx=if(shape==23)c(-.55,0,.55,0) else c(-.56,0,.56)
   dy=if(shape==23)c(0,-.55,0,.55) else c(.42,-.58,.42)
   add(polygonGrob(X(x[i]+sz*dx),Y(y[i]+sz*dy),gp=gpar(fill=c,col=edge,lwd=lw*4/3,linejoin="mitre")))
 }
}
titleg=function(x,y,id,label,col=ink){
 txt(x,y,id,12,ink,TRUE)
 txt(x+16,y+.5,label,9.6,col,TRUE)
}
scale_to=function(a,b,x,y) function(v) x+(v-a)/(b-a)*(y-x)
xaxis=function(l,r,y,xx,labs,title,ty=y+23){
 line(l,y,r,y,axiscol,.55);line(xx,y,xx,y+3,axiscol,.55)
 txt(xx,y+10,labs,7.7,j=.5)
 if(nzchar(title))txt((l+r)/2,ty,title,8.6,j=.5)
}
yaxis=function(l,r,yy,labs,title="",x=l-26,mid=mean(range(yy))){
 line(l,yy,r,yy,rule,.5);txt(l-5,yy,labs,7.7,j=1)
 if(nzchar(title))txt(x,mid,title,8.5,rot=90,j=.5)
}
curve_g=function(x,y,col,shape=21,dash=1,sz=4){
 line(head(x,-1),head(y,-1),tail(x,-1),tail(y,-1),col,1.15,dash)
 dot(x,y,col,sz,shape)
}
key=function(x,y,label,col,shape=21,ln=TRUE){
 if(ln)line(x,y,x+13,y,col,1.2)
 dot(x+6.5,y,col,4.7,shape)
 txt(x+17,y,label,8.1)
}
pair_ids=c("14580 / 16879","12251 / 23597","16879 / 73661   Baseline","16879 / 73661   Follow-up","16879 / 23597","23597 / 73661 *","92415 / 206285 *")
# 01. Expression matching
fig1=function(){
 H=5.6*72;begin(H)
 a=rd("pairs"); s=rd("summary"); u=rd("platform_draws"); n=rd("negative_draws")
 stopifnot(nrow(n)==500,nrow(u)==500)
 titleg(12,15,"A","Autosomal expression matches")
 dot(280,15,ref,4.1);txt(287,15,"Pair or draw median*",8.1)
 dot(407,15,"white",5.8,23,ink,1);txt(414,15,"Median",8.1)
 xx=scale_to(0,1,121,434); yy=seq(49,157,18)
 txt(13,33,"GSE comparison",8.1,ink,TRUE)
 txt(490,33,"Median r",8.1,ink,TRUE,1)
 boxg(11,76,492,112,"#FCF3EE")
 line(11,c(40,76,112,130),492,c(40,76,112,130))
 ticks=seq(0,1,.2);line(xx(ticks),40,xx(ticks),168,rule,.55)
 set.seed(110)
 for(i in 1:7){
   v=if(i<6) a$r[a$group==i] else if(i==6)u$median_r else n$median_r
   col=c(teal,teal,brick,brick,ref,violet,ref)[i]; target=i%in%3:4
   txt(13,yy[i],pair_ids[i],7.8,if(target)brick else ink,target)
   jy=sample(seq(-5,5,length.out=length(v)))
   dot(xx(v),yy[i]+jy,adjustcolor(col,if(i>5).29 else .88),if(i>5)1.85 else 3.2,21,NA)
   dot(xx(median(v)),yy[i],"white",6.5,23,ink,1.1)
   txt(490,yy[i],sprintf("%.3f",median(v)),8.1,if(target)brick else ink,target,1)
 }
 xaxis(115,440,168,xx(ticks),sprintf("%.1f",ticks),"Pearson r")
 panel()
 for(k in 1:2){
   x=c(12,262)[k];l=x+32;r=x+224;t=234;b=338
   titleg(x,211,LETTERS[k+1],c("Reciprocal match count","Separation of the best match")[k])
   field=c("n","median_gap")[k];br=if(k==1) seq(-.5,23.5,1) else seq(0,.18,.01)
   v=hist(n[[field]],br,plot=FALSE)$counts; w=hist(u[[field]],br,plot=FALSE)$counts
   obs=s[[field]][3];xx=scale_to(br[1],max(br),l,r);yy=scale_to(0,160,b,t)
   yaxis(l,r,yy(c(0,50,100,150)),c(0,50,100,150),"Draws",x+4)
   boxg(xx(head(br,-1)),yy(v),xx(tail(br,-1)),b,pale,"white",.5)
   line(xx(head(br,-1)),yy(w),xx(tail(br,-1)),yy(w),violet,1.2)
   line(xx(br),yy(c(0,w)),xx(br),yy(c(w,0)),violet,1.2)
   line(xx(obs),t,xx(obs),b,brick,1.35)
   txt(xx(obs)+if(k==1)-4 else 4,t+4,if(k==1)as.character(obs) else sprintf("%.3f",obs),8.5,brick,TRUE,if(k==1)1 else 0)
   at=if(k==1)seq(0,20,5) else seq(0,.18,.03)
   xaxis(l,r,b,xx(at),if(k==1)at else sprintf("%.2f",at),c("Reciprocal pairs","Median gap in Pearson r")[k])
   panel()
 }
 boxg(48,381,59,388,pale);txt(64,384.5,"92415 / 206285",8.3)
 line(184,384.5,196,384.5,violet,1.4);txt(201,384.5,"23597 / 73661",8.3)
 line(315,384.5,327,384.5,brick,1.4);txt(332,384.5,"16879 / 73661 at baseline",8.3)
 panel()
}

# 02. Validation bias
fig2=function(){
 begin(5.6*72)
 p=rd("pool");p=p[match(c("naive","stable_cluster","mnn_cluster","stable_keep1","stable_keep2","mnn_keep1","mnn_keep2"),p$scenario),]
 t=rd("transfer");s=subset(rd("leakage"),model=="ridge");a=rd("disjoint")
 stopifnot(nrow(p)==7,all(p$lo<p$auc),all(p$hi>p$auc))
 titleg(12,15,"A","Counting paired records")
 l=99;r=239;xx=scale_to(.5,1,l,r);yy=seq(41,151,length.out=7);at=seq(.5,1,.1)
 line(xx(at),31,xx(at),163)
 line(12,mean(yy[3:4]),r,mean(yy[3:4]),axiscol,.5,2)
 txt(12,yy,c("47 independent","17 pairs clustered","21 pairs clustered","17 keep 16879","17 keep 73661","21 keep 16879","21 keep 73661"))
 cc=c(ref,teal,brick,teal,teal,brick,brick)
 line(xx(p$lo),yy,xx(p$hi),yy,cc,1.1)
 for(k in c("lo","hi"))line(xx(p[[k]]),yy-2,xx(p[[k]]),yy+2,cc,.8)
 dot(xx(p$auc),yy,cc,5.2)
 xaxis(l,r,163,xx(at),sprintf("%.1f",at),"AUC with 95% bootstrap CI")
 panel()
 titleg(12,215,"C","Transfer across studies")
 yy=seq(255,350,length.out=6)
 line(xx(at),246,xx(at),363)
 line(12,mean(yy[3:4]),r,mean(yy[3:4]),axiscol,.5,2)
 txt(12,yy,paste(t$train,"to",t$test))
 line(xx(t$ridge),yy,xx(t$centroid),yy,axiscol,1.1)
 dot(xx(t$ridge),yy,teal,5.5,21)
 dot(xx(t$centroid),yy,ref,6,24)
 key(95,233,"Ridge",teal,21,FALSE);key(155,233,"Centroid",ref,24,FALSE)
 xaxis(l,r,363,xx(at),sprintf("%.1f",at),"AUC in the test cohort")
 panel()
 for(k in 1:2){
   offset=(k-1)*200; top=31+offset;b=163+offset
   titleg(262,15+offset,c("B","D")[k],c("Controlled training overlap","Disjoint chromosome sets")[k])
   l=301;r=485;xx=scale_to(0,1,l,r)
   yy=scale_to(0,c(.50,.20)[k],b,top)
   at=if(k==1)seq(0,.5,.1) else seq(0,.20,.05)
   yaxis(l,r,yy(at),if(k==1)sprintf("%.1f",at) else sprintf("%.2f",at),"Mean paired AUC difference",266)
   if(k==1){
     for(i in 1:3){
       d=s[s$rule==c("stable","mnn","exact")[i],];d=d[order(d$fraction),]
       col=c(teal,brick,violet)[i];sh=c(21,24,22)[i]
       curve_g(xx(d$fraction),yy(d$mean_diff),col,sh,sz=4.4)
       key(l+4,top+7+12*(i-1),c("17 longitudinal pairs","21 baseline pairs","Exact copies in 92415")[i],col,sh)
     }
   } else {
     for(i in 1:2){
       d=a[a$match_parity==i-1,];d=d[order(d$fraction),]
       col=c(teal,brick)[i];sh=c(21,24)[i]
       curve_g(xx(d$fraction),yy(d$delta_ridge),col,sh,sz=4.4)
       key(l+4,top+7+12*(i-1),c("Match even, fit odd","Match odd, fit even")[i],col,sh)
     }
   }
   xaxis(l,r,b,xx(seq(0,1,.25)),seq(0,100,25),"Test cases represented in training (%)")
   panel()
 }
}
scores=c("global","myeloid","mono","fibro","Arijs5","TREM1")
labs=c("Global","Myeloid","Mono/Mac","Stroma","Arijs-5","TREM1")
# 03. Both matrices have the same scale. Only two distinct correlations are negative.
fig3=function(){
 begin(4.3*72);a=rd("correlations"); ids=c(scores,"Pan5","NNLS")
 pal=grDevices::colorRamp(c(brick,"white",teal))
 heat=function(v){cc=pal((v+1)/2);rgb(cc[,1],cc[,2],cc[,3],maxColorValue=255)}
 for(i in 1:2){
  k=c("GSE92415","GSE206285")[i];d=a[a$cohort==k,];v=as.matrix(d[match(ids,d$score),ids])
  stopifnot(max(abs(v-t(v)))<1e-8,all(diag(v)==1),all(v>=-.10),all(v<=1))
  x=c(12,261)[i];titleg(x,15,LETTERS[i],paste(k,c("   Golimumab","   Ustekinumab")[i]))
  txt(x+231,15,paste("n =",c(87,550)[i]),8.5,ink,FALSE,1)
  cell=23.2;left=x+45;top=32;pos=(seq_len(8)-.5)*cell;right=left+8*cell
  label=c(labs,"Pan5","NNLS")
  txt(left-5,top+pos,label,7.65,j=1)
  txt(left+pos+1,top+8*cell+6,label,7.65,j=1,rot=48)
  for(m in 1:8)for(n in 1:8){
   r=v[m,n];l=left+(n-1)*cell;t=top+(m-1)*cell
   boxg(l,t,l+cell,t+cell,heat(r),"white",.85)
   txt(l+cell*.5,t+cell*.5,sprintf("%.2f",r),7.65,if(r>.73)"white" else "#081E2E",j=.5)
  }
  line(left+6*cell,top,left+6*cell,top+8*cell,ink,.65)
  line(left,top+6*cell,right,top+6*cell,ink,.65)
  panel()
 }
 txt(59,279,"Spearman correlation",8.5,ink,TRUE)
 at=c(-.10,0,.2,.4,.6,.8,1);xx=scale_to(-.1,1,169,443)
 b=seq(-.1,1,length.out=277)
 boxg(xx(head(b,-1)),275,xx(tail(b,-1))+.18,283,heat(head(b,-1)))
 boxg(169,275,443,283,NA,axiscol,.4)
 line(xx(at),283,xx(at),286,axiscol,.5)
 txt(xx(at),293,sprintf("%.1f",at),7.7,j=.5)
 panel()
}

# 04. Joint logistic models, primary endpoints, NNLS adjustment
fig4=function(){
 begin(5.5*72);a=rd("joint")
 stopifnot(nrow(a)==36,all(a$lo>=1/8),all(a$hi<=8),all(a$lo<a$OR),all(a$hi>a$OR))
 for(i in 1:2){
  off=(i-1)*181; y=15+off; top=y+32;b=top+109; yy=seq(top+8,b-8,length.out=6)
  txt(12,y,c("GSE92415     Week 6 nonresponse","GSE206285     Week 8 nonremission")[i],9.3,ink,TRUE)
  txt(490,y,c("59 treated, 28 placebo","364 treated, 186 placebo")[i],8.2,ink,FALSE,1)
  line(12,y+9,492,y+9,axiscol,.6)
  for(k in 1:6)if(k%%2==1)boxg(12,yy[k]-8.4,492,yy[k]+8.4,soft)
  txt(14,yy,c("Global","Myeloid","Mono/Mac","Stroma*","Arijs-5","TREM1"),7.9)
  panel()
  for(j in 1:3){
    term=c("active","placebo","interaction")[j]
    z=a[a$endpoint==c("W6_NR","W8_nonremission")[i]&a$term==term,]
    z=z[match(scores,z$score),];stopifnot(!anyNA(z$OR))
    x=c(63,210,357)[j];l=x+5;r=x+127;xx=function(v)scale_to(-3,3,l,r)(log2(v))
    cc=c(teal,brick,violet)[j]
    titleg(x,y+21,LETTERS[(i-1)*3+j],c(c("Golimumab","Ustekinumab")[i],"Placebo","Score × treatment")[j],cc)
    line(xx(1),top,xx(1),b,ref,.8,2)
    line(xx(z$lo),yy,xx(z$hi),yy,cc,1.15)
    for(k in c("lo","hi"))line(xx(z[[k]]),yy-1.9,xx(z[[k]]),yy+1.9,cc,.78)
    dot(xx(z$OR),yy,cc,5.2,c(21,22,23)[j])
    xaxis(l,r,b,xx(2^(-3:3)),c("1/8","1/4","1/2","1","2","4","8"),
          if(i==1)"" else c("OR per SD","OR per SD","Ratio of ORs")[j])
    panel()
  }
 }
 txt(12,379,"* Exploratory stroma score. All estimates show 95% CIs after NNLS adjustment. GSE92415 also includes baseline Mayo.",8.1)
 panel()
}
# S1. Empirical null distributions
figS1=function(){
 begin(5.6*72);a=rd("reliability1000");z=rd("null1000")
 a=a[match(scores[1:4],a$model),]
 for(i in 1:4){
   x=if(i%%2)12 else 261;off=if(i<=2)0 else 184
   titleg(x,15+off,LETTERS[i],c("Whole tissue","Myeloid cells","Monocytes and macrophages","Stroma (exploratory)")[i])
   u=z[z$lineage==a$model[i],];v=u$auc[u$iteration>0]
   obs=a$observed[i]
   stopifnot(length(v)==1000,abs(obs-u$auc[u$iteration==0])<1e-10,abs(a$p[i]-(1+a$exceed[i])/1001)<1e-8)
   h=hist(v,breaks=seq(0,1,.04),plot=FALSE)
   stopifnot(sum(h$counts)==1000,max(h$counts)<=120)
   l=x+33;r=x+224;top=43+off;b=151+off
   xx=scale_to(0,1,l,r);yy=scale_to(0,120,b,top)
   txt(l,30+off,sprintf("AUC %.4f",obs),8.3,brick,TRUE)
   txt(l+68,30+off,sprintf("P = %.3f",a$p[i]),8.2)
   txt(l+126,30+off,sprintf("BH q = %.3f",a$BH[i]),8.2)
   yaxis(l,r,yy(seq(0,120,30)),seq(0,120,30),"Permutations",x+4)
   boxg(xx(head(h$breaks,-1)),yy(h$counts),xx(tail(h$breaks,-1)),b,pale,"white",.55)
   line(xx(obs),top,xx(obs),b,brick,1.45)
   at=seq(0,1,.2)
   xaxis(l,r,b,xx(at),sprintf("%.1f",at),"Three-fold mean AUC")
   panel()
 }
 boxg(123,384,134,391,pale);txt(139,387.5,"1,000 label permutations",8.2)
 line(283,387.5,295,387.5,brick,1.45);txt(301,387.5,"Observed AUC",8.2)
 panel()
}
# 05. Descriptive enrichment in simulated cohorts
fig5=function(){
 begin(5*72);a=rd("primary")
 for(i in 1:4){
   x=if(i%%2)12 else 261;off=if(i<=2)0 else 172
   d=a[a$model==c("tissue","budget","myeloid","myeloid")[i],]
   d=d[match(LETTERS[1:4],d$scenario),]
   v=d[[c("my_hit","my_hit","state_hit","state_pass")[i]]]
   stopifnot(all(d$B==100),all(v>=0 & v<=1))
   titleg(x,15+off,LETTERS[i],c("Whole tissue","Whole tissue, fixed selection","Myeloid cells","Myeloid cells, selection filter")[i])
   txt(x+16,29+off,c("Myeloid enrichment","Myeloid enrichment at ~10% selected","Inflammatory monocyte enrichment","Same as C with 5–20% of cells selected")[i],8.3)
   l=x+31;r=x+229;t=54+off;b=143+off
   yy=scale_to(0,1,b,t);xx=l+(1:4-.5)*(r-l)/4
   at=seq(0,1,.25);yaxis(l,r,yy(at),paste0(at*100,"%"))
   cols=c(ref,brick,teal,violet)
   idx=v>0;boxg(xx[idx]-15,yy(v[idx]),xx[idx]+15,b,cols[idx])
   line(l,b,r,b,axiscol,.5)
   txt(xx,yy(v)-7,sprintf("%.0f%%",v*100),8.4,ink,TRUE,.5)
   txt(xx,b+10,c("Null","Abundance","State","Both"),7.8,j=.5)
   panel()
 }
 txt(252,343,"Percentage of 100 simulated cohorts per scenario meeting the indicated criterion",8.4,ink,j=.5)
 panel()
}
slug=c("Overlap","Validation_bias","Correlations","Trial_interactions","Pseudobulk","Permutations")
make=function(i){
 get(paste0("fig",if(i==6)"S1" else i))()
 stopifnot(!length(G$l))
 nm=if(i==6)"FigS1_Permutations" else sprintf("Fig%02d_%s",i,slug[i]); h=G$H/72
 render=function(){on.exit(grDevices::dev.off());print(G$canvas)}
 ragg::agg_png(file.path("PNG",paste0(nm,".png")),width=7,height=h,units="in",res=300,background="white",bitsize=8)
 render()
 grDevices::cairo_pdf(file.path("PDF",paste0(nm,".pdf")),width=7,height=h,family=font,bg="white",onefile=FALSE)
 render()
 message(nm,"   7 x ",h," in")
}
ids=commandArgs(trailingOnly=TRUE);ids[ids=="S1"]=6;ids=as.integer(ids);if(!length(ids))ids=1:6
for(i in ids)make(i)



