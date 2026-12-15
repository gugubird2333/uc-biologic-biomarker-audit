for(expr in parse("outputs/Phase56/experiment.R")){
 if(grepl("^if \\(worker == 0",deparse(expr)[1]))break
 eval(expr)
}
# Recreate identical pseudo-bulks and check nonlinearity of the rank-score calibration.
body(simulate)[[length(body(simulate))]]=quote({
 methods=list(raw=lm(scale(score)~y),linear=lm(scale(score)~y+my),log=lm(scale(score)~y+log(my)),spline=lm(scale(score)~y+splines::ns(my,df=3)))
 do.call(rbind,lapply(names(methods),function(h){
  b=summary(methods[[h]])$coef["y",]
  data.frame(j,i,n,base,delta,scenario,adjust=h,beta=b[1],p=b[4],row.names=NULL)
 }))
})
body(simulate)[[length(body(simulate))-1]]=quote(NULL)
d=do.call(rbind,lapply(1:400,function(i)do.call(simulate,grid[i,])))
check=read.csv("outputs/Phase56/simulations.csv")
stopifnot(max(abs(d$beta[d$adjust=="linear"]-check$adj[seq(1,800,2)]))<1e-8)
write.csv(d,"outputs/Phase56/nonlinear_draws.csv",row.names=FALSE)
a=aggregate(cbind(beta,positive=p<.05&beta>0,negative=p<.05&beta<0)~scenario+adjust,d,mean)
print(a);write.csv(a,"outputs/Phase56/nonlinear.csv",row.names=FALSE)
