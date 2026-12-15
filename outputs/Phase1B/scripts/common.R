options(Seurat.object.assay.version="v3",stringsAsFactors=FALSE)
out="outputs/Phase1B/"
wt=function(x,f) write.csv(x,paste0(out,f,".csv"),row.names=FALSE,fileEncoding="UTF-8")
rd=function(x)readRDS(paste0("work/b/",x,".rds"))
sv=function(x,f)saveRDS(x,paste0("work/b/",f,".rds"))
ann=function(k) {
 mono=grepl("monocytes|macrophage|^M[012]",k)
 my=mono|grepl("^DCs|Neutrophil|Eosinophil|Cycling myeloid",k)
 fib=grepl("fibroblast|^S[123]($| |\\.|a|b)|FRCs",k,ignore.case=TRUE)
 data.frame(myeloid=my,mono=mono,fibro=fib)
}
panel=c("myeloid","mono","fibro")
exclude=c("LYZ","AIF1","LST1","TYROBP","FCER1G","CTSS","CD14","CD68","ITGAM","PTPRC","CSF1R","SPI1","CD33","CD163","CD74","COL1A1","COL1A2","DCN","LUM","COL3A1","PDGFRA")

