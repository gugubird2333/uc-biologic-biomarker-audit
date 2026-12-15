cs=readRDS("work/processed/classes.rds");cs$pos=cs$coef>0
if(!any(cs$pos))stop("No positive cells")
# Positive cells vs all remaining cells within each donor.
z=do.call(rbind,lapply(sort(unique(cs$annotation)),function(k){
 do.call(rbind,lapply(split(cs,cs$sample),function(m){
  this=m$annotation==k
  a=sum(this&m$pos);b=sum(this&!m$pos);c=sum(!this&m$pos);d=sum(!this&!m$pos)
  data.frame(annotation=k,donor=m$sample[1],n=a+b,positive=a,ref_n=c+d,ref_pos=c,delta=a/max(a+b,1)-c/(c+d),logOR=log((a+.5)*(d+.5)/(b+.5)/(c+.5)))
 }))
}))
write.csv(z,"outputs/pilot/enrichment_by_donor.csv",row.names=F)
# Test donor-level differences, without treating cells as independent replicates.
w=do.call(rbind,lapply(split(z,z$annotation),function(t){
 r=t[t$n>=5,]
 e=nrow(r)>=4 & sum(t$n)>=30
 p=if(e && sd(r$delta)>0)t.test(r$delta,alternative="greater")$p.value else NA_real_
 data.frame(annotation=t$annotation[1],n=sum(t$n),positive=sum(t$positive),donors=nrow(r),support=sum(r$delta>0),OR=if(nrow(r))exp(mean(r$logOR)) else NA_real_,mean_delta=mean(r$delta),min_LOO=if(nrow(r)>=2)min((sum(r$delta)-r$delta)/(nrow(r)-1)) else NA_real_,p=p)
}))
w$FDR=p.adjust(w$p,"BH")
w$sign_p=mapply(function(x,n,ok)if(ok)binom.test(x,n,p=.5,alternative="greater")$p.value else NA_real_,w$support,w$donors,!is.na(w$p))
w$sign_FDR=p.adjust(w$sign_p,"BH")
w$pass=with(w,!is.na(FDR)&FDR<.05&OR>2&support>=4&min_LOO>0)
w=w[order(w$FDR,-w$mean_delta),]
write.csv(w,"outputs/pilot/enrichment.csv",row.names=F,fileEncoding="UTF-8")
print(head(w,10))

