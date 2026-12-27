options(digits=16)
v=read.delim('native/polygenic_local/lava_joint48_v1/run_full_v1/BIVAR_FDR.tsv',na.strings=c("NA",""),quote='',comment.char='',check.names=FALSE)
stopifnot(nrow(v)==119760,!anyDuplicated(v[c('LOC','pair')]))
print(table(v$status));sel=which(is.finite(v$bivar_p))
v$q_native=NA_real_
v$q_native[sel]=stats::p.adjust(v$bivar_p[sel],method='BH')
print(c(length(sel),sum(v$q_native<.05,na.rm=T),max(abs(v$q_native-v$q_48_family),na.rm=T)))
write.table(v[sel,c('LOC','CHR','START','STOP','trait1','trait2','rho','rho_lower','rho_upper','bivar_p','q_native','status')],'tables/LAVA_diagnoses_tested.tsv',quote=FALSE,row.names=FALSE,sep='\t')
print(table(v$trait1[v$q_native<.05&is.finite(v$q_native)],v$trait2[v$q_native<.05&is.finite(v$q_native)]))
for(a in c('grid','sources','cfa')){
 d=read.delim(paste0('native/',a,'/input.tsv'))
 f=readRDS(paste0('native/',a,'/fit.rds'))
 stopifnot(identical(as.character(d$trait),colnames(f$S)),all(is.finite(f$V)),isSymmetric(unname(f$V)))
 z=grep('^h2 Z:',readLines(paste0('native/',a,'/joint_ldsc.log')),value=T)
 stopifnot(length(z)==nrow(d))
 d$h2_Z_native_log=as.numeric(sub('^h2 Z: ','',z))
 write.table(d,paste0('tables/QC_',a,'.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
}
for(path in c('native/results/construct/JOINT_FIT.rds','native/results/ldsc_primary/fit_raw.rds','native/joint15_results_rounding_compatible/fit_raw.rds')){
 f=readRDS(path)
 print(list(path,colnames(f$S),dim(f$V),isSymmetric(unname(f$V)),range(eigen(f$S,symmetric=T,only.values=T)$values),range(eigen(f$V,symmetric=T,only.values=T)$values)))
}
