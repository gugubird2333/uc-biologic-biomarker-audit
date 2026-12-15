source("outputs/Phase1B/scripts/common.R")
source("outputs/Phase1B/scripts/nnls.R")
auc=function(y,s)mean(outer(s[y==1],s[y==0],">")+0.5*outer(s[y==1],s[y==0],"=="))
ref=rd("ref");outtab=NULL
for(g in c("GSE92415","GSE206285")){
 d=read.csv(paste0(out,g,"_scores.csv"))
 d=d[d$active==1,]
 e=2^rd(g)$m[rownames(ref$ref),d$gsm]
 set.seed(20261214)
 for(i in 1:30){
  fold=ave(d$y,d$y,FUN=function(a)sample(rep(1:5,length.out=length(a))))
  pp=matrix(0,nrow(d),4)
  for(j in 1:5){
   ix=fold==j; tr=which(!ix)
   d$fraction=estimate(ref$ref,e,ref$prior,tr)[,"Myeloid"]
   f=if(g=="GSE92415")y~fraction+mayo else y~fraction
   for(h in 1:4){
    formula=if(h==1)f else update(f,paste(".~.+",panel[h-1]))
    pp[ix,h]=predict(glm(formula,data=d[!ix,],family=binomial),newdata=d[ix,],type="link")
   }
  }
  vals=apply(pp,2,function(v)auc(d$y,v))
  outtab=rbind(outtab,data.frame(gse=g,repeat_id=i,lineage=panel,base=vals[1],full=vals[-1],delta=vals[-1]-vals[1]))
 }
}
wt(outtab,"fold_calibration")
sumtab=aggregate(cbind(base,full,delta)~lineage+gse,outtab,mean)
print(sumtab);wt(sumtab,"fold_summary")
