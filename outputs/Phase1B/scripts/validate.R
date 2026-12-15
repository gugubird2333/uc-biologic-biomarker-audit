source("outputs/Phase1B/scripts/common.R")
source("outputs/Phase1B/scripts/nnls.R")
sigs=rd("signatures");ref=rd("ref")
score=function(x,g){
 stopifnot(all(g%in%rownames(x)))
 colMeans(x[g,,drop=F])
}
std=function(x)as.numeric(scale(x))
auc=function(y,s)mean(outer(s[y==1],s[y==0],">")+0.5*outer(s[y==1],s[y==0],"=="))
cv=function(d,f1,f2){
 set.seed(20261214)
 q=replicate(30,{
 fold=ave(d$y,d$y,FUN=function(a)sample(rep(1:5,length.out=length(a))))
 pp=matrix(0,nrow(d),2)
 for(i in 1:5){
 j=fold==i
 for(l in 1:2)pp[j,l]=predict(glm(list(f1,f2)[[l]],data=d[!j,],family=binomial),newdata=d[j,],type="link")
 }
 c(auc(d$y,pp[,1]),auc(d$y,pp[,2]))
 })
 rowMeans(q)
}
stat=NULL;perf=NULL;qc=NULL
for(g in c("GSE92415","GSE206285")){
 ob=rd(g);m=ob$m;d=ob$d;anti=g=="GSE92415"
 est=estimate(ref$ref,2^m,ref$prior)
 stopifnot(identical(rownames(est),d$gsm),max(abs(rowSums(est)-1))<1e-6)
 d=cbind(d,as.data.frame(est));d$my=std(d$Myeloid);d$st=std(d$Stroma)
 ranks=apply(m,2,rank)/nrow(m)
 d$pan=std(score(ranks,c("LYZ","AIF1","LST1","TYROBP","FCER1G","CTSS")))
 print(c(g,cor(d$pan,d$my,method="spearman"),range(d$Myeloid)))
 for(k in names(sigs)) d[[k]]=std(score(ranks,sigs[[k]]))
 wt(d,paste0(g,"_scores"))
 for(k in names(sigs)){
 d$score=d[[k]]
 for(endpoint in if(anti)"W6_NR" else c("W8_not_remission","W8_not_healed")){
 x=d;if(endpoint=="W8_not_healed")x$y=x$mh
 x=x[!is.na(x$y),];tr=x[x$active==1,];pl=x[x$active==0,]
 adjust=if(anti)"my+mayo" else "my"
 base=as.formula(paste("y~",adjust));full=update(base,.~.+score)
 record=function(a,f,term,model){
 mod=glm(f,data=a,family=binomial())
 bet=summary(mod)$coef[term,]
 data.frame(gse=g,lineage=k,endpoint=endpoint,model=model,n=nrow(a),events=sum(a$y),OR=exp(bet[1]),low=exp(bet[1]-1.96*bet[2]),high=exp(bet[1]+1.96*bet[2]),p=bet[4],converged=mod$converged,minfit=min(fitted(mod)),maxfit=max(fitted(mod)))
 }
 stat=rbind(stat,record(tr,y~score,"score","crude"),record(tr,full,"score","adjusted"),
 record(pl,full,"score","placebo"),record(x,update(full,.~.+active+score:active),"score:active","interaction"),
 record(tr,update(full,.~.-my+pan),"score","pan_marker"),
 record(tr,update(full,.~.+st),"score","plus_stroma"))
 a=cv(tr,base,full)
 perf=rbind(perf,data.frame(gse=g,lineage=k,endpoint=endpoint,n=nrow(tr),score_auc=auc(tr$y,tr$score),r_my=cor(tr$score,tr$my),r_pan=cor(tr$score,tr$pan),VIF=1/(1-summary(lm(if(anti)score~my+mayo else score~my,data=tr))$r.squared),cv_base=a[1],cv_full=a[2],delta=a[2]-a[1]))
 }
 }
}
stat$BH=NA_real_
for(i in list(which(stat$model=="adjusted"&stat$endpoint=="W6_NR"),which(stat$model=="interaction"&stat$endpoint!="W8_not_healed"),which(stat$model=="adjusted"&stat$endpoint=="W8_not_remission"))){
 if(length(i))stat$BH[i]=p.adjust(stat$p[i],"BH",n=if(stat$model[i[1]]=="interaction")6 else 3)
}
wt(stat,"logistic");wt(perf,"performance");print(stat[!is.na(stat$BH),]);print(perf)

