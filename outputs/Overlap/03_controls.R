library(data.table);library(matrixStats);setDTthreads(3)
list2env(readRDS("work/overlap/core.rds"),.GlobalEnv)
source("outputs/Overlap/common.R")
ref=function(i,expected){
 f=paste0("work/overlap/ref",i,".gz");stopifnot(file.size(f)==expected)
 con=gzfile(f);z=readLines(con,100);close(con)
 get1=function(k)gsub('"','',strsplit(grep(paste0("^!Sample_",k,"\t"),z,value=T),"\t")[[1]][-1])
 tit=get1("title");ids=get1("geo_accession")
 stopifnot(all(get1("platform_id")=="GPL570"))
 use=if(i==14580)grepl("^UC.*_beforeT$",tit) else grepl("/W0",tit)
 patients=sub("_beforeT$|/.*","",tit[use]);p=unique(patients)
 md=data.frame(title=tit,gsm=ids,include=use)
 w(md,paste0("audit_",i))
 ids=ids[use]
 u=fread(f,skip=which(z=="!series_matrix_table_begin"),sep="\t",select=c("ID_REF",ids),colClasses=list(character="ID_REF"),fill=T)
 stopifnot(tail(u$ID_REF,1)=="!series_matrix_table_end",nrow(u)==54676,!anyDuplicated(u$ID_REF))
 u=u[-nrow(u)];m=as.matrix(u[,..ids]);rownames(m)=u$ID_REF
 stopifnot(all(is.finite(m)),min(m)>=0,quantile(m,.99)>100)
 m=log2(m+1)
 M=sapply(p,function(a)rowMeans(m[,patients==a,drop=F]))
 an=fread("work/raw/GPL570.annot.gz",skip="ID\tGene title",quote="",sep="\t",select=c(1,3,4),colClasses="character",fill=T)
 setnames(an,c("id","gene","ent"));an=an[match(rownames(M),id)]
 ok=an$gene%in%g&!grepl("///",an$ent,fixed=T)&!startsWith(rownames(M),"AFFX")
 v=data.table(gene=an$gene[ok],M[ok,,drop=F])[,lapply(.SD,median),by=gene]
 mm=as.matrix(v[,-1]);rownames(mm)=v$gene
 stopifnot(all(g%in%rownames(mm)),identical(colnames(mm),p))
 a=if(i==14580)x else t1
 md=b[b$gse==if(i==14580)"GSE16879" else "GSE23597",]
 q=pairsM(mm,a);q$gsm1=sapply(p,function(a)paste(ids[patients==a],collapse="|"))
 q$gsm2=md$gsm[match(q$id2,md$patient)];q$sameGSM=q$gsm1==q$gsm2;q$sameID=q$id1==q$id2
 q$dose_match=if(i==14580)NA else sapply(p,function(a)strsplit(tit[use][patients==a][1],"/")[[1]][2])==sub("/kg","",md$dose[match(q$id2,md$patient)])
 q$raw_log_r=diag(cor(mm[g,],a[g,q$id2]))
 w(q,paste0("match_",i));print(q[,c("id1","id2","mnn","sameGSM","sameID","dose_match","raw_log_r")]);q
}
pos=ref(14580,3296705);act=ref(12251,6618978)
aux=pairsM(x,t1);aux2=pairsM(t1,y);w(aux,"aux16879_23597");w(aux2,"aux23597_73661")
N=read.csv("outputs/Overlap/negative_draws.csv")
allpairs=list(pos,act,d,h,aux,aux2)
S=do.call(rbind,lapply(allpairs,statsM))
U=read.csv("outputs/Overlap/platform_draws.csv");S=rbind(S,as.list(sapply(N,median)),as.list(sapply(U,median)))
S=data.frame(group=c("14580 vs 16879","12251 vs 23597","16879 vs 73661 pre","16879 vs 73661 post","16879 vs 23597","23597 vs 73661","92415 vs 206285 median","23597 vs 73661 median"),denominator=c(24,22,23,23,24,23,23,23),S)
print(S);w(S,"summary")
U=read.csv("outputs/Overlap/platform_draws.csv")
fig=function(){
 layout(matrix(c(1,1,2,3),2,byrow=T),heights=c(1.5,1))
 par(family="sans",las=1,mar=c(3.6,10,2.2,1),mgp=c(2.2,.65,0),bty="n")
 cols=c("#077D71","#368B83","#AC4826","#C86B31","#687888","#687888","#687888")
 plot(0,type="n",xlim=c(-.04,1.03),ylim=c(.5,7.5),yaxt="n",xlab="Pearson r    |    Dots show pairs or resampled medians (*)    |    Diamonds show medians",ylab="",main="A    Autosomal expression matches",adj=0)
 abline(v=seq(0,1,.2),col="#E5EAEE");axis(2,at=7:1,labels=c(S$group[1:5],"23597 vs 73661 *","92415 vs 206285 *"),tick=F,cex.axis=.83)
 set.seed(110)
 for(i in 1:7){if(i<6){a=allpairs[[i]];v=a$r[a$mnn]}else v=if(i==6)U$median_r else N$median_r
 points(v,8-i+sample(seq(-.21,.21,length.out=length(v))),col=adjustcolor(cols[i],if(i<6).86 else .24),pch=16,cex=if(i<6).85 else .48);points(median(v),8-i,pch=5,cex=1.6,lwd=2)}
 par(mar=c(3.6,3.6,2.2,1))
 for(i in c(1,3)){
 v=N[[i]];o=S[3,i+2];br=if(i==1)seq(-.5,23.5,1) else seq(0,.18,.01)
 H=hist(U[[i]],breaks=br,plot=FALSE)
 hist(v,breaks=br,col="#91ACB8",border="white",ylim=c(0,max(H$counts,hist(v,breaks=br,plot=F)$counts)*1.18),xlab=if(i==1)"Reciprocal pairs" else "Median top minus runner-up r",ylab="Draws",main=if(i==1)"B    Match count" else "C    Match separation",adj=0)
 lines(br,c(H$counts,0),type="s",lwd=2,col="#07564D")
 if(i==1)legend("topright",c("92415 / 206285","23597 / 73661","16879 / 73661"),col=c("#91ACB8","#07564D",cols[3]),lwd=c(7,2,2),bty="n",cex=.8,inset=c(.24,0))
 abline(v=o,col=cols[3],lwd=2.5);text(o,par("usr")[4]*.84,format(round(o,3)),pos=2,col=cols[3],font=2)
 }}
pdf("outputs/Overlap/comparison.pdf",width=10,height=7.4);fig();dev.off()
png("outputs/Overlap/comparison.png",width=1600,height=1184,res=160);fig();dev.off()

