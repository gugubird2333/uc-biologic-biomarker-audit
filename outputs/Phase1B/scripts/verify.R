source("outputs/Phase1B/scripts/common.R")
library(Matrix)
x=do.call(rbind,lapply(panel,function(k){
 a=rd(paste0("original",k));b=rd(paste0("cache",k));stopifnot(identical(a,b))
 data.frame(lineage=k,fold=1,identical=identical(a,b),max_abs_delta=max(abs(a$Beta-b$Beta)))
}))
print(x);wt(x,"cache_agreement")
