# Descriptive screen only. Reciprocal matches cannot establish identity.
mat=lapply(c("GSE23597","GSE16879","GSE73661"),function(g)readRDS(paste0("work/processed/",g,".rds")))
names(mat)=c("GSE23597","GSE16879","GSE73661")
screen=function(idx){
 a=mat[[idx[1]]];b=mat[[idx[2]]]; genes=intersect(rownames(a),rownames(b))
 std=function(x){u=x[genes,];s=apply(u,1,sd);u=(u-rowMeans(u))/pmax(s,0.1);u[] = pmin(pmax(u,-3),3);u}
 z=cor(std(a),std(b))
 ix=max.col(z,ties.method="first");rev=max.col(t(z),ties.method="first")
 out=data.frame(group1=names(mat)[idx[1]],patient1=rownames(z),group2=names(mat)[idx[2]],nearest2=colnames(z)[ix],r=apply(z,1,max),next_r=apply(z,1,function(x)sort(x,decreasing=T)[2]),reciprocal=rev[ix]==seq_len(nrow(z)))
 print(c(names(mat)[idx],nrow(out),sum(out$reciprocal),min(out$r),median(out$r),max(out$r)))
 out
}
out=do.call(rbind,combn(1:3,2,screen,simplify=F))
write.csv(out,"outputs/audit/similarity_screen.csv",row.names=F)
