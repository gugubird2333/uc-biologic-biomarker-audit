if(file.exists("outputs/IG_pair_v3/samples.csv"))setwd("outputs/IG_pair_v3")
s=read.csv("samples.csv");v=subset(s,cohort=="GSE73661");p=read.csv("visit.csv")
stopifnot(all(v$gsm==p$gsm),all(v$group==p$group),all(v$group==ifelse(p$MES<=1,"R","NR")),all(v$group==sub(".*UC (NR|R) W.*","\\1",p$title)))
p$match=v$match
adj=read.csv("adjusted.csv")
genes=c("IGFBP5","C11orf96")
calc=function(d,gene,set,removed){
 x=d[d$group=="NR",gene];y=d[d$group=="R",gene];n=length(x);m=length(y)
 z=data.frame(set,removed,gene,NR=n,R=m,meanNR=mean(x),meanR=mean(y),medianNR=median(x),medianR=median(y),delta=NA,L=NA,U=NA,g=NA,SMD_L=NA,SMD_U=NA,P=NA,Welch=NA,Welch_L=NA,Welch_U=NA,exact=NA)
 if(n*m==0||n+m<3)return(z)
 t=t.test(x,y,var.equal=TRUE);df=n+m-2;se=sqrt(1/n+1/m)
 J=exp(lgamma(df/2)-log(df/2)/2-lgamma((df-1)/2))
 ci=function(q)uniroot(function(a)suppressWarnings(pt(t$statistic,df,ncp=a))-q,interval=c(-50,50),tol=1e-9)$root*se
 z[,10:16]=list(mean(x)-mean(y),t$conf.int[1],t$conf.int[2],J*unname(t$statistic)*se,ci(.975),ci(.025),t$p.value)
 if(min(n,m)>1){w=t.test(x,y);z[,17:19]=list(w$p.value,w$conf.int[1],w$conf.int[2])}
 z$exact=wilcox.test(x,y,exact=TRUE)$p.value;z
}
all=list()
for(gene in genes){
 for(drop in c(0,17,21)){
 ix=if(drop==0)rep(TRUE,nrow(v)) else if(drop==17)v$match!="longitudinal" else v$match=="unmatched"
 all=c(all,list(calc(v[ix,],gene,"W0",drop),calc(p[ix,],gene,"W4-6",drop)))
 for(k in c("patient","array"))all=c(all,list(calc(adj[adj$unit==k&adj$drop==drop,],gene,k,drop)))
 d=subset(s,cohort=="GSE16879")
 if(drop==17)d=subset(d,match!="longitudinal")
 if(drop==21)d=subset(d,match=="unmatched")
 all=c(all,list(calc(d,gene,"GSE16879_only",drop)))
 }
 pf=read.csv("post_pairs.csv")
 all=c(all,list(calc(p[!p$gsm%in%pf$baseline73661,],gene,"W4-6_post_pairs",nrow(pf))))
}
a=do.call(rbind,all)
write.csv(a,"effects.csv",row.names=FALSE,na="")
print(subset(a,!set%in%c("GSE16879_only","array"))[,c(1:5,10:17,20)],digits=4)
# Approximate box edges read from original image, pixels from top of crop (425,1960)-(1135,2470).
ref=matrix(c(398,361,312,299,232,191,370,363,353,343,332,321),ncol=3,byrow=T)
ref=7+(390-ref)*4/(390-120)
box=function(d)do.call(rbind,lapply(genes,function(g)do.call(rbind,lapply(c("R","NR"),function(k)quantile(d[d$group==k,g],c(.25,.5,.75))))))
q=rbind(ref,box(v),box(p));colnames(q)=c("Q1","median","Q3")
write.csv(data.frame(source=rep(c("Figure5G_approx","W0","W4-6"),each=4),gene=rep(genes,each=2),group=c("R","NR"),q),"boxes.csv",row.names=F)
print(c(W0=mean(abs(box(v)-ref)),post=mean(abs(box(p)-ref))))

z=subset(s,cohort=="GSE12251")
zz=aggregate(z[genes],z[c("pid","group")],mean)
extra=do.call(rbind,lapply(genes,function(g)rbind(calc(zz,g,"GSE12251_only",24),calc(subset(adj,unit=="patient"&drop==19),g,"patient",19),calc(subset(adj,unit=="array"&drop==19),g,"array",19))))
write.csv(rbind(a,extra),"effects.csv",row.names=FALSE,na="")
print(extra[,c(1:5,10:16)],digits=4)


