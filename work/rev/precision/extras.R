# Exploratory sensitivity to treatment-dependent abundance slopes
a=read.csv("outputs/Phase1B/GSE92415_patients.csv")
b=read.csv("outputs/Freeze/GSE92415_frozen.csv")
stopifnot(identical(a$gsm,b$gsm))
d=cbind(a,b[,c("z_global","z_NNLS","z_Pan5")])
forms=c("y~z_global*active+z_NNLS+mayo","y~z_global*active+z_Pan5+mayo","y~z_global*active+z_NNLS*active+mayo","y~z_global*active+z_Pan5*active+mayo")
out=do.call(rbind,lapply(forms,function(f){
 m=glm(as.formula(f),data=d,family=binomial())
 stopifnot(m$converged,m$rank==length(coef(m)))
 z=unname(coef(summary(m))["z_global:active",])
 data.frame(model=f,OR=exp(z[1]),lo=exp(z[1]-1.96*z[2]),hi=exp(z[1]+1.96*z[2]),p=z[4])
}))
print(out);write.csv(out,"slopes.csv",row.names=FALSE)
x=read.csv("outputs/Phase56/primary_draws.csv")
print(with(subset(x,scenario=="A" & model=="budget"),table(split,myP<.05)))

