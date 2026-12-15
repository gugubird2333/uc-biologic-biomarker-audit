w=function(d,n)write.csv(d,paste0("outputs/Overlap/",n,".csv"),row.names=FALSE,na="")
std=function(m){u=m[g,,drop=F];u=(u-rowMeans(u))/pmax(rowSds(u),.1);u[]=pmin(pmax(u,-3),3);u}
pairsM=function(a,b){
 z=cor(std(a),std(b));j=max.col(z,ties.method="first");i=seq_len(nrow(z));v=z[cbind(i,j)]
 rev=max.col(t(z),ties.method="first")[j]==i
 z[cbind(i,j)]=-Inf
 data.frame(id1=colnames(a),id2=colnames(b)[j],r=v,gap=v-rowMaxs(z),mnn=rev)
}
statsM=function(d)with(d,data.frame(n=sum(mnn),median_r=median(r[mnn]),median_gap=median(gap[mnn]),median_best=median(r)))

