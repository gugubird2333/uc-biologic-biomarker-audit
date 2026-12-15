source("outputs/Phase1B/scripts/common.R")
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
a=read.csv(paste0(out,"logistic.csv"))
a=subset(a,endpoint!="W8_not_healed"&model%in%c("crude","adjusted","interaction"))
a$y=match(a$lineage,c("fibro","mono","myeloid"))+ifelse(a$gse=="GSE92415",4,0)
a$y1=a$y+ifelse(a$model=="interaction",0,ifelse(a$model=="crude",.15,-.15))
a$txt=sprintf("%.2f   (%.2f–%.2f)",a$OR,a$low,a$high)
ink="#163451";sea="#0A746D";grey="#718397"
theme_set(theme_minimal(base_size=12,base_family="Microsoft YaHei")+theme(panel.grid=element_blank(),axis.title=element_blank(),axis.text=element_text(color=ink),plot.title=element_text(face="bold",size=14,color=ink),plot.margin=margin(10,18,10,8),legend.position="none"))
one=function(z,title,left){
 p=ggplot(z,aes(y=y1,x=OR,colour=model))+geom_vline(xintercept=1,color="#8191A4",linetype=2)+geom_hline(yintercept=4,color="#DCE3EB")+
 geom_segment(aes(x=low,xend=high,yend=y1),linewidth=.85)+geom_point(size=2.5)+
 geom_text(aes(label=txt,x=6),hjust=0,size=3.4)+
 scale_x_log10(limits=c(.13,40),breaks=c(.25,.5,1,2,4),labels=c("0.25","0.5","1","2","4"))+
 scale_y_continuous(limits=c(.5,7.5),breaks=c(7,6,5,3,2,1),labels=rep(c("全髓系","单核 / 巨噬","基质 *"),2))+
 scale_colour_manual(values=c(crude=grey,adjusted=sea,interaction=ink))+labs(title=title)
 if(!left)p=p+theme(axis.text.y=element_blank())
 p
}
p=one(subset(a,model!="interaction"),"用药组    灰色为未校正，绿色为校正后",TRUE)+one(subset(a,model=="interaction"),"试验内交互    用药组与安慰剂组的 OR 之比",FALSE)
p=p+plot_annotation(title="UC 诱导治疗   |   校正后各评分的置信区间均跨过 1",subtitle="上半区    戈利木单抗，6 周未应答（59 人用药，28 人安慰剂）        下半区    乌司奴单抗，8 周未缓解（364 人用药，186 人安慰剂）",caption="每升高 1 个标准差的 OR 及 95% 置信区间，横轴为对数尺度。两试验均校正髓系相对丰度，戈利木单抗另校正基线 Mayo。\n* 基质模型超出预定细胞占比，仅作探索。两项试验的终点不同，不能比较换药获益。",theme=theme(plot.title=element_text(size=20,color=ink,face="bold"),plot.subtitle=element_text(color=grey,size=12,margin=margin(6,0,14,0)),plot.caption=element_text(hjust=0,size=11,color=grey),plot.margin=margin(22,18,16,24)))
ggsave(paste0(out,"effects.png"),p,width=14,height=7.7,dpi=120,bg="white",device=ragg::agg_png)
