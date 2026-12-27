options(digits=17)
read=function(file)read.delim(file.path('tables',paste0(file,'.tsv')),na.strings=c('','NA'),quote='',comment.char='',check.names=FALSE)
check=function(file,key,p,q,n){
 a=read(file);stopifnot(!anyDuplicated(a[key]))
 b=a[[p]];ok=is.finite(b);stopifnot(sum(ok)<=n)
 native=stats::p.adjust(b[ok],method='BH',n=n)
 delta=max(abs(native-a[[q]][ok]))
 print(list(file,p,n,sum(ok),sum(native<.05),delta))
 stopifnot(delta<1e-6)
 z=a[ok,key,drop=FALSE];z$P=b[ok];z$family_size=n;z$BH=native
 write.table(z,file.path('internal',paste0(file,'_',p,'.tsv')),sep='\t',row.names=FALSE,quote=FALSE)
}
for(z in c('assoc_mcp','hetero_mcp'))check('SCDRS_CELL_ASSOCIATION_ALL88',c('trait','group'),z,paste0(z,'_BH88'),88)
check('MR_DIAGNOSTIC_GRID',c('exposure','outcome'),'P','q_BH80',80)
for(z in c('corrected','difference'))check('MRLAP_ALL80_ELIGIBILITY_AND_RESULTS',c('exposure','outcome'),paste0(z,'_P'),paste0(z,'_q_BH48'),48)
check('REPLICATION_RESULTS_ALL3','pair','p','q_BH3',3)
