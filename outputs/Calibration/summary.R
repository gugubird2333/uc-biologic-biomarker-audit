out="outputs/Calibration/"
w=function(x,f) write.csv(x,paste0(out,f,".csv"),row.names=FALSE)
ref=read.csv("outputs/Phase56/primary_draws.csv")
readAll=function(dir,B){
 x=do.call(rbind,lapply(1:200,function(i)read.csv(paste0("work/",dir,"/",i,".csv"))))
 stopifnot(all(x$flag==0),all(is.finite(x$T)))
 z=do.call(rbind,lapply(split(x,list(x$id,x$model)),function(d){
   t=d[1,];s=which(ref$scenario==t$scenario & ref$j==t$j & ref$model==t$model)
   stopifnot(length(s)==1,t$pos==ref$pos[s],t$mypos==ref$mypos[s],t$selected==ref$pos[s]+ref$neg[s],abs(exp(-t$T)-ref$myP[s])<1e-9)
   b=sum(d$T[-1]>=t$T-1e-10);n=nrow(d)-1
   stopifnot(all(d$iter==0:n),n<=B,n==B||b>=ceiling(.05*(B+1)-1))
   lower=(1+b)/(B+1);upper=(1+b+B-n)/(B+1)
   stopifnot(lower>=.05||upper<.05)
   data.frame(t[,c("scenario","model","j","split","pos","mypos","selected","T")],raw_p=ref$myP[s],raw=ref$myP[s]<.05,permutations=n,exceed=b,p_lower=lower,p_upper=upper,calibrated=upper<.05,gate=t$selected>=.05*450 & t$selected<=.20*450)
 }))
 stopifnot(nrow(z)==400)
 z
}
summ=function(z){
 do.call(rbind,lapply(split(z,list(z$model,z$scenario)),function(a){
   stopifnot(nrow(a)==100)
   ci=binom.test(sum(a$calibrated),100)$conf.int
   data.frame(scenario=a$scenario[1],model=a$model[1],raw=sum(a$raw),calibrated=sum(a$calibrated),lo=ci[1],hi=ci[2],split1=sum(a$calibrated[a$split==1]),split2=sum(a$calibrated[a$split==2]),gate=sum(a$gate),both=sum(a$calibrated&a$gate),median_pct=median(a$selected)/4.5,actual=sum(a$permutations),full=sum(a$permutations==100))
 }))
}
s=readAll("cal",20);print(summ(s))
if(!file.exists("work/cal100/1.csv"))quit()
z=readAll("cal100",100)
w(z,"cohorts");w(summ(z),"rates");print(summ(z));w(s[,c("scenario","model","j","calibrated")],"screen20")
# Paired comparison of simulation outcomes. Monte Carlo variation only.
set.seed(3165)
paired=do.call(rbind,lapply(c("tissue","budget"),function(k){
 a=subset(z,model==k&scenario=="A");b=subset(z,model==k&scenario=="B")
 stopifnot(all(a$j==b$j),all(a$split==b$split))
 dif=b$calibrated-a$calibrated
 boot=replicate(10000,mean(unlist(lapply(split(dif,a$split),sample,replace=TRUE))))
 data.frame(model=k,only_B=sum(dif==1),only_A=sum(dif== -1),difference=mean(dif),lower=quantile(boot,.025),upper=quantile(boot,.975))
}))
print(paired);w(paired,"paired")

# Compare a fixed, uncensored prefix only. Later permutations stop adaptively.
draws=do.call(rbind,lapply(1:200,function(i)read.csv(paste0("work/cal100/",i,".csv"))))
w(draws,"refits")
early=subset(draws,iter<=5)
stopifnot(nrow(early)==2400)
diag=aggregate(cbind(all_positive_myeloid=pos>0&pos==mypos,none_positive=pos==0,positive=pos,myeloid=mypos)~model+scenario+observed,data=transform(early,observed=iter==0),FUN=mean)
print(diag);w(diag,"composition")
# Reference split is fixed; estimate simulation error with a stratified paired bootstrap.
# The 20-permutation pass/fail uses the same first draws as the main run.
for(i in seq_len(nrow(z))){
 h=subset(draws,j==z$j[i]&model==z$model[i]&scenario==z$scenario[i]&iter<=20 & iter>0)
 stopifnot(all(h$T<z$T[i]-1e-10)==s$calibrated[i])
}

