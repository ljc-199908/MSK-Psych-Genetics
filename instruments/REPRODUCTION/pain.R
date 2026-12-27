library(data.table)
library(coloc)
setDTthreads(1)
print(sessionInfo())
G="../wave2/analyses/cartilage_qtl"
N=fread(file.path(G,"region_index/REGION_NOMINATIONS.tsv"))
stopifnot(nrow(N)==377L,uniqueN(N$LOC)==216L)
dataset=function(d,quant){
 a=list(snp=d$variant,beta=d$beta,varbeta=d$se^2,type=if(quant)"quant" else "cc")
 if(quant){
  stopifnot(all(d$N>0),all(is.finite(d$N)))
  a$sdY=coloc:::sdY.est(a$varbeta,d$maf,d$N)
 }
 a
}
est=function(a,b,prefix){
 invisible(capture.output(fit<-coloc::coloc.abf(a,b,p1=1e-4,p2=1e-4,p12=1e-5)))
 r=fit$results
 z=as.list(unname(fit$summary[2:6]))
 stopifnot(abs(sum(unlist(z))-1)<1e-8, setequal(a$snp,r$snp))
 z[[6]]=r$snp[which.max(r$SNP.PP.H4)]
 setNames(z,paste0(prefix,c(paste0("_PP",0:4),"_shared_top")))
}
ans=list()
for(loc in unique(N$LOC)){
 f=file.path(G,sprintf("work/regions/%06d/gwas.tsv.gz",loc))
 d=fread(cmd=paste("gzip -dc",shQuote(f)),na.strings=c("","NA"))
 d=d[!duplicated(d,by=c("trait","variant")) & !duplicated(d,by=c("trait","variant"),fromLast=TRUE)]
 d=d[is.finite(se)&se>0&is.finite(beta)&between(p,0,1)&between(maf,.01,.99)]
 for(k in which(N$LOC==loc)){
  q=N[k];factor=q$layer=="factor12"
  tr=strsplit(q$pair,if(factor)"_" else "|",fixed=TRUE)[[1]]
  l=lapply(c(tr,"PAIN"),function(x)d[trait==x])
  ids=sort(Reduce(intersect,lapply(l,function(x)x$variant)))
  stopifnot(length(ids)>=100,length(tr)==2)
  a=lapply(1:3,function(j) dataset(l[[j]][match(ids,variant)],j==3||factor))
  v=c(est(a[[1]],a[[2]],"AB"),est(a[[1]],a[[3]],"AP"),est(a[[2]],a[[3]],"BP"))
  code=if(min(v$AB_PP4,v$AP_PP4,v$BP_PP4)>=.8 && length(unique(c(v$AB_shared_top,v$AP_shared_top,v$BP_shared_top)))==1)"THREE_PAIRWISE_SCREENS_COMPATIBLE_WITH_SHARED_SIGNAL" else if(max(v$AP_PP3,v$BP_PP3)>=.8)"PAIRWISE_SCREEN_SUPPORTS_DISTINCT_SIGNAL" else if(v$AB_PP4>=.8)"MSK_PSYCH_PAIRWISE_SUPPORT_PAIN_UNCERTAIN" else "UNRESOLVED_PAIRWISE_PATTERN"
  ans[[k]]=as.data.table(c(list(LOC=loc,layer=q$layer,pair=q$pair,n_common=length(ids),status=code),v))
 }
 if(length(ans)%%20==0)cat("Progress",loc,length(ans),"\n")
}
z=rbindlist(ans);print(z[,.N,by=status]);stopifnot(nrow(z)==377L)
fwrite(z,"pain.tsv",sep="\t")
