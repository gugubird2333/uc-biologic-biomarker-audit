# Design sensitivity, GSE92415. Run with Rscript from project root.
# Conditional on measured covariates. No power calculation at the observed OR.
a=read.csv("outputs/Phase1B/GSE92415_patients.csv")
b=read.csv("outputs/Freeze/GSE92415_frozen.csv")
stopifnot(nrow(a)==87,identical(a$gsm,b$gsm),!anyDuplicated(a$gsm))
d=cbind(a,b[,c("z_global","z_NNLS")])
fit=glm(y~z_global*active+z_NNLS+mayo,d,family=binomial())
X=model.matrix(fit);N=nrow(X);K=ncol(X)
stopifnot(colnames(X)[K]=="z_global:active",abs(coef(fit)[K]-.82687553)<1e-6)
f0=glm(y~z_global+active+z_NNLS+mayo,d,family=binomial())
# Hold pooled logit slope at the common-slope fit and vary the between-arm contrast.
# Common slope here is the arm-size weighted average of the two slopes.
# Keep each arm's expected risk equal to its observed event rate.
B=4000;set.seed(271831)
U=matrix(runif(N*B),N)
test=function(y){
 g=try(suppressWarnings(glm.fit(X,y,family=binomial())),silent=TRUE)
 if(inherits(g,"try-error")||!g$converged||g$rank<K)return(NA_real_)
 se=sqrt(chol2inv(qr.R(g$qr))[K,K])
 g$coefficients[K]/se
}
one=function(r){
 lp=predict(f0)+log(r)*d$z_global*(d$active-mean(d$active))
 for(arm in 0:1){
   j=d$active==arm
   shift=uniroot(function(h)mean(plogis(lp[j]+h))-mean(d$y[j]),c(-20,20),tol=1e-10)$root
   lp[j]=lp[j]+shift
 }
 z=apply(U<plogis(lp),2,function(v)test(as.numeric(v)))
 hit=(!is.na(z)) & abs(z)>qnorm(.975)
 p=mean(hit)
 data.frame(interaction_OR=r,simulations=B,failures=sum(is.na(z)),rejection_rate=p,MCSE=sqrt(p*(1-p)/B))
}
v=do.call(rbind,lapply(c(1,1.5,2,2.5,3,3.5,4,4.5,5,6,8),one))
print(v)
write.csv(v,"GSE92415_sensitivity.csv",row.names=FALSE)
ind=which(v$rejection_rate>=.8)[1];ii=c(ind-1,ind)
print(exp(approx(v$rejection_rate[ii],log(v$interaction_OR[ii]),.8)$y))


