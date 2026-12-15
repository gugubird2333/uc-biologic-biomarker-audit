for(expr in parse("outputs/Phase56/experiment.R")){
 if(grepl("^if \\(worker == 0",deparse(expr)[1]))break
 eval(expr)
}
fitone=function(z,x,y,k){
 if(k=="myeloid")return(NULL)
 g=rownames(z$x);n=length(y);v=normalize.quantiles(cbind(x[g,],z$x))
 X=cor(v[,1:n],v[,-(1:n)]);a=.005
 set.seed(123)
 b=Scissor:::APML1(X,y,family="binomial",penalty="Net",alpha=a,Omega=z$net,nlambda=100)
 l=which.min(abs(b$fit$nzero-.1*ncol(X)))
 cf=as.numeric(b$Beta[-1,l]);pos=cf>0;my=z$meta$my;state=z$meta$state
 e=enrich(pos,my);h=enrich(pos[my],state[my])
 data.frame(model=k,alpha=a,cells=length(cf),pos=sum(pos),neg=sum(cf<0),flag=b$flag[l],fraction=mean(cf!=0),mypos=sum(my&pos),statepos=sum(pos&state),myOR=e[1],myP=e[2],stateOR=h[1],stateP=h[2],recall=mean(pos[state]),other=mean(pos[my&!state]),row.names=NULL)
}
for(id in 1:400){
 path=paste0("work/p56/budget",id,".csv")
 if(file.exists(path))next
 z=do.call(simulate,grid[id,])
 write.csv(z,path,row.names=FALSE)
 if(id%%25==0)cat(id,"\n")
}
