out="outputs/Phase4/"
wt=function(x,n) write.csv(x,paste0(out,n,".csv"),row.names=FALSE)
fr="outputs/Freeze/"
source(paste0(fr,"nnls.R"))
ref=readRDS(paste0(fr,"reference_v1.rds"))
scores=names(readRDS(paste0(fr,"scores_v1.rds"))$scores)
ep=c("W6_NR","W8_nonremission","W8_nonhealing")
tracks=c("NNLS","Pan5")
cohort=function(e){
 g=if(e==ep[1])"GSE92415" else "GSE206285"
 ob=readRDS(paste0("work/b/",g,".rds"));d=ob$d
 a=read.csv(paste0(fr,g,"_frozen.csv"),colClasses=c(id="character"))
 stopifnot(all(a$gse==g),identical(a$gsm,d$gsm),identical(as.character(d$id),a$id),identical(d$gsm,colnames(ob$m)),!anyDuplicated(d$id),!anyDuplicated(a$gsm),all(d$active==as.integer(!grepl("Placebo",d$arm))),all(d$include))
 x=2^ob$m[rownames(ref$ref),]
 stopifnot(max(abs(estimate(ref$ref,x,ref$prior)[,"Myeloid"]-a$Myeloid))<1e-8)
 if(e==ep[3])d$y=d$mh
 if(e==ep[1])stopifnot(!anyNA(d$mayo))
 i=which(!is.na(d$y))
 list(d=cbind(d[i,],a[i,-(1:3)]),x=x[,i],g=g)
}
auc=function(y,p){k=sum(y);(sum(rank(p)[y==1])-k*(k+1)/2)/(k*(length(y)-k))}
# Joint model with common covariate slopes. Firth by maximizing Jeffreys-penalized log likelihood.
firth=function(X,y){
 fun=function(b,gradient=FALSE){
  eta=drop(X%*%b);p=plogis(eta);w=p*(1-p);I=crossprod(X,w*X)
  if(gradient){h=w*rowSums((X%*%solve(I))*X);return(-drop(crossprod(X,y-p+h*(.5-p))))}
  -sum(y*eta-pmax(0,eta)-log1p(exp(-abs(eta))))-.5*as.numeric(determinant(I,logarithm=TRUE)$modulus)
 }
 z=optim(rep(0,ncol(X)),fun,function(b)fun(b,TRUE),method="BFGS",control=list(reltol=1e-13,maxit=500))
 b=z$par;stopifnot(z$convergence==0,max(abs(fun(b,T)))<.001)
 p=plogis(X%*%b);list(b=b,V=solve(crossprod(X,as.numeric(p*(1-p))*X)))
}
