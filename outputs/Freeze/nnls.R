# Linear mixtures on a donor-balanced reference, relative RNA weights.
estimate=function(ref,expr,prior,train=seq_len(ncol(expr))){
 stopifnot(all(rownames(ref)%in%rownames(expr)))
 q=expr[rownames(ref),,drop=F];mu=as.numeric(ref%*%prior)
 q=q/rowMeans(q[,train,drop=FALSE])*mu
 w=1/pmax(apply(ref,1,max),1)
 a=ref*w;y=q*w
 mat=crossprod(a);rhs=crossprod(a,y)
 h=vapply(seq_len(ncol(y)),function(i)quadprog::solve.QP(mat,rhs[,i],diag(ncol(a)))$solution,numeric(ncol(a)))
 h[]=pmax(0,h);rownames(h)=colnames(a);colnames(h)=colnames(q)
 t(sweep(h,2,colSums(h),"/"))
}
