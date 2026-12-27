suppressPackageStartupMessages({library(data.table);library(GenomicSEM)})
setDTthreads(1);stopifnot(as.character(packageVersion("GenomicSEM"))=="0.0.5")
h=Sys.getenv("H");g=Sys.getenv("G");ref=file.path(Sys.getenv('base'),'LD_REFERENCE/eur_w_ld_chr')
paths=function(folder,nm)setNames(file.path(folder,paste0(nm,'.sumstats.gz')),nm)
a=paths(file.path(h,'global48/joint15_inputs_rounding_compatible'),c("KNEE","HIP","DISC","SPONDYLOSIS","RA","PSA","AS","OSTEOPOROSIS","MDD","ADHD","SCZ","BIP","ANX","PTSD","PAIN"))
b=paths(file.path(g,'inputs/construct'),c("F4","MIXED","MCP"))
u=paths(file.path(h,'source_comparisons/inputs/eligible'),c('KNEE_OA','M17','MDD_noUKBB','ICD_MDD'))
run=function(label,files){
 out=file.path(Sys.getenv('D'),label);dir.create(out);setwd(out)
 if(file.exists("fit.rds"))return()
 v=names(files); print(files)
 l=lapply(files,function(p){
 t=fread(cmd=paste('gzip -dc',p),select=c('SNP','A1','A2','Z','N'))
 stopifnot(!anyDuplicated(t$SNP),!anyNA(t),all(t$N>0),all(is.finite(t$Z)),all(t$A1!=t$A2)); t})
 key=sort(Reduce(intersect,lapply(l,'[[','SNP')))
 z=lapply(l,function(t)t[match(key,SNP)])
 ref1=z[[1]]$A1;ref2=z[[1]]$A2
 ok=lapply(z,function(t)(t$A1==ref1&t$A2==ref2)|(t$A1==ref2&t$A2==ref1))
 keep=Reduce('&',ok);stopifnot(sum(keep)>=200000)
 inputs=paste0(v,'.sumstats.gz')
 for(i in seq_along(z)){
  t=z[[i]];stopifnot(identical(t$SNP,key))
  flip=t$A1!=ref1 & keep
  t[flip,c("A1","A2","Z"):=.(A2,A1,-Z)]
  stopifnot(identical(t$A1[keep],ref1[keep]),identical(t$A2[keep],ref2[keep]))
  fwrite(t[keep],inputs[i],sep='\t')
  fwrite(data.table(trait=v[i],source=files[i],source_n=nrow(l[[i]]),intersect_n=length(key),allele_reject=sum(!ok[[i]]),flip_n=sum(flip),final_n=sum(keep),minN=min(t$N[keep]),maxN=max(t$N[keep])),'input.tsv',sep='\t',append=i>1)
 }
 fwrite(data.table(SNP=key,keep=keep),'mask.tsv.gz',sep='\t')
 rm(l,z);gc()
 fit=GenomicSEM::ldsc(traits=inputs,sample.prev=rep(NA_real_,length(v)),population.prev=rep(NA_real_,length(v)),ld=ref,wld=ref,trait.names=v,n.blocks=200,stand=FALSE,chisq.max=Inf,ldsc.log='joint')
 stopifnot(identical(colnames(fit$S),v))
 saveRDS(fit,'fit.rds')
 for(k in c('S','V','I','N'))write.table(fit[[k]],paste0(k,'.tsv'),sep='\t',quote=FALSE,col.names=NA)
}
for(n in c("cfa","sources","grid"))tryCatch(run(n,switch(n,cfa=c(a[1:4],b),sources=c(u,b[2:3]),grid=c(a,b[3]))),error=function(e)cat('ERROR',n,conditionMessage(e),'\n'))

