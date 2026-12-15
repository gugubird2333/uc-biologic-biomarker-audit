source("outputs/scripts/02_bulk.R")
a=readRDS("work/processed/GSE16879.rds");b0=readRDS("work/processed/GSE73661.rds")
ap=proc("GSE16879",TRUE);bp=proc("GSE73661",TRUE)
genes=intersect(rownames(a),rownames(b0));set.seed(20261214)
g1=sample(genes,floor(length(genes)/2));g2=setdiff(genes,g1)
cat(length(genes),"shared genes\n")
matchset=function(x,y,g){
 std=function(m){u=m[g,];u=(u-rowMeans(u))/pmax(apply(u,1,sd),.1);u[]=pmin(pmax(u,-3),3);u}
 z=cor(std(x),std(y))
 j=max.col(z,ties.method="first")
 ifelse(max.col(t(z),ties.method="first")[j]==seq_along(j),colnames(z)[j],NA)
}
res=data.frame(id16879=colnames(a),base=matchset(a,b0,genes),halfA=matchset(a,b0,g1),halfB=matchset(a,b0,g2),post=matchset(ap,bp,genes))
res$both_halves=with(res,!is.na(base)&!is.na(halfA)&!is.na(halfB)&base==halfA&base==halfB)
res$both_visits=with(res,!is.na(base)&!is.na(post)&base==post)
print(res);print(colSums(!is.na(res)));print(colSums(res[,6:7]))
write.csv(res,"outputs/audit/overlap_recheck.csv",row.names=F,na="")
