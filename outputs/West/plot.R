o="outputs/West/"
m=read.csv(paste0(o,"benchmark.csv"))
ink="#183348";teal="#096C73";red="#C45124";violet="#665497"
fig=function(){
 par(mar=rep(0,4),family="Arial",xaxs="i",yaxs="i")
 plot.new();plot.window(c(0,504),c(396,0))
 tx=function(x,y,s,size=8,col=ink,b=F,j=0)text(x,y,s,adj=c(j,.5),font=if(b)2 else 1,col=col,cex=size/10)
 for(i in 1:3){
 y=13+122*(i-1)
 tx(12,y,LETTERS[i],12,b=T);tx(30,y,c("Golimumab, week 6 nonresponse","Ustekinumab, week 8 nonremission","Ustekinumab, week 8 mucosal nonhealing")[i],9.7,b=T)
 tx(491,y,c("GSE92415   n = 87","GSE206285   n = 550","GSE206285   n = 542")[i],8,j=1)
 a=subset(m,track=="NNLS"&endpoint==c("W6_NR","W8_nonremission","W8_nonhealing")[i])
 stopifnot(nrow(a)==7,a$score[7]=="West20")
 yy=y+32+(0:6)*12.6
 rect(12,y+10,492,y+25,col="#EDF3F6",border=NA)
 rect(12,yy[7]-6,492,yy[7]+6,col="#DCF2EF",border=NA)
 tx(15,y+17,"Score",8.3,b=T);tx(96,y+17,"Active OR",8.3,teal,T,.5);tx(160,y+17,"Placebo OR",8.3,red,T,.5)
 tx(277,y+17,"Interaction OR (95% CI)",8.3,violet,T,.5);tx(407,y+17,"P",8.3,b=T,j=.5);tx(465,y+17,"ΔAUC",8.3,b=T,j=.5)
 tx(15,yy,c("Global","Myeloid","Mono/Mac","Stroma*","Arijs-5","TREM1","West20"))
 tx(96,yy,sub(" .*","",a$active),8,teal,j=.5);tx(160,yy,sub(" .*","",a$placebo),8,red,j=.5)
 tx(277,yy,gsub("-","–",a$interaction),8,violet,j=.5)
 tx(407,yy,sprintf("%.3f",a$interaction_p),8,j=.5);tx(465,yy,sprintf("%+.3f",a$delta_auc),8,j=.5)
 }
 tx(12,380,"NNLS adjustment. P refers to the interaction. ΔAUC is the mean change in held-out active-arm AUC. * Exploratory.",8)
}
ragg::agg_png(paste0(o,"West.png"),width=7,height=5.5,units="in",pointsize=10,res=300);fig();dev.off()
cairo_pdf(paste0(o,"West.pdf"),width=7,height=5.5,pointsize=10,family="Arial");fig();dev.off()

